import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {DatabaseSync} from 'node:sqlite';
import test from 'node:test';
import worker from '../workers/reading/index.mjs';

const schema = readFileSync(new URL('../workers/reading/schema.sql', import.meta.url), 'utf8');
const origin = 'https://dapengfeng.github.io';
const day = '2026-12-31';
const visit = {day, id: 'a'.repeat(32), returning: false};
const view = {day, id: 'b'.repeat(32), page: '012345abcdef', foreground: 1, active: 0};

// Exercise the actual schema, upserts and triggers. Only the D1 binding is simulated.
function fixture(t) {
  const db = new DatabaseSync(':memory:');
  t.after(() => db.close());
  db.exec(schema);
  const DB = {
    prepare: sql => ({bind: (...args) => ({run: () => db.prepare(sql).run(...args)})}),
    batch: statements => statements.map(statement => statement.run())
  };
  let now = Date.parse('2026-12-31T15:59:59Z');
  t.mock.method(Date, 'now', () => now);
  return {
    db,
    time: iso => { now = Date.parse(iso); },
    cleanup: () => worker.scheduled({scheduledTime: now}, {DB}),
    rows: table => db.prepare(`SELECT * FROM ${table}`).all().map(row => ({...row})),
    send(event, {path = '/v1/read', method = 'POST', body = JSON.stringify(event), headers = {}} = {}) {
      return worker.fetch(new Request('https://reading.invalid' + path, {
        method, headers: {Origin: origin, 'Content-Type': 'text/plain;charset=UTF-8', ...headers},
        body, duplex: 'half'
      }), {DB});
    }
  };
}

test('only a simple POST from the production origin can write and no response exposes data', async t => {
  const {send, rows} = fixture(t);
  for (const method of ['GET', 'HEAD', 'OPTIONS', 'PUT', 'DELETE']) {
    assert.equal((await send(undefined, {method})).status, 405);
  }
  for (const path of ['/', '/v1/read/', '/v1/read?url=private', '/v1/read?', '/reports']) {
    assert.equal((await send(visit, {path})).status, 404);
  }
  for (const Origin of ['', 'null', 'http://dapengfeng.github.io', origin + '.invalid']) {
    const response = await send(visit, {headers: {Origin}});
    assert.equal(response.status, 403);
    assert.equal(response.headers.get('Access-Control-Allow-Origin'), null);
  }
  for (const type of ['', 'application/json', 'text/plain;other=unexpected', 'text/plain;charset=utf-16']) {
    assert.equal((await send(visit, {headers: {'Content-Type': type}})).status, 415);
  }
  for (const headers of [{DNT: '1'}, {'Sec-GPC': '1'}]) await send(visit, {headers});
  assert.deepEqual(rows('recent_visits'), []);
  const response = await send(visit, {headers: {'Content-Type': 'text/plain'}});
  assert.equal(response.status, 204);
  assert.equal(response.headers.get('Access-Control-Allow-Origin'), origin);
  assert.equal(response.headers.get('Access-Control-Allow-Credentials'), null);
  assert.equal(response.headers.get('Cache-Control'), 'no-store');
  assert.equal(await response.text(), '');
});

test('the byte limit is enforced on streamed input independently of Content-Length', async t => {
  const {send, rows} = fixture(t);
  assert.equal((await send(visit, {headers: {'Content-Length': '513'}})).status, 413);
  const body = new ReadableStream({
    start(controller) {
      controller.enqueue(new TextEncoder().encode(JSON.stringify(visit).padEnd(512)));
      controller.enqueue(new Uint8Array([32]));
      controller.close();
    }
  });
  assert.equal((await send(visit, {body})).status, 413);
  assert.deepEqual(rows('recent_visits'), []);
  assert.equal((await send(visit, {body: JSON.stringify(visit).padEnd(512)})).status, 204);
});

test('reject malformed, mixed, extra or non-scalar fields and invalid duration bounds', async t => {
  const {send, rows} = fixture(t);
  for (const body of ['', '{', new Uint8Array([255])]) assert.equal((await send(null, {body})).status, 400);
  for (const event of [
    null, [], {}, {day, id: visit.id}, {...visit, returning: 1}, {...visit, url: 'private'},
    {...visit, id: visit.id.toUpperCase()}, {...visit, id: [visit.id]}, {...view, id: 'ab'},
    {...view, returning: false}, {...view, page: [view.page]}, {...view, page: '/blog/example'},
    {...view, page: view.page.toUpperCase()}, {...view, foreground: 86401}, {...view, foreground: 0},
    {...view, foreground: '1'}, {...view, foreground: 1.5}, {...view, active: -1},
    {...view, active: 2}, {...view, active: 0.5}, {...view, active: null}
  ]) assert.equal((await send(event)).status, 400, JSON.stringify(event));
  assert.deepEqual(rows('recent_visits'), []);
  assert.deepEqual(rows('recent_views'), []);
  assert.equal((await send({...view, foreground: 86400, active: 86400})).status, 204);
});

test('browser-day retries and reading snapshots count independently, once per ID', async t => {
  const {send, rows} = fixture(t);
  for (const event of [visit, visit, {...visit, returning: true}, {...visit, id: 'c'.repeat(32), returning: true}]) {
    assert.equal((await send(event)).status, 204);
  }
  assert.deepEqual(rows('daily_visits'), [{day, browser_days: 2, returning_days: 1}]);
  assert.deepEqual(rows('daily_reading'), []);
  for (const [foreground, active] of [[1, 0], [35, 29], [40, 30], [40, 30], [20, 19], [130, 119], [150, 120], [151, 120]]) {
    assert.equal((await send({...view, foreground, active})).status, 204);
  }
  const page = 'abcdef012345';
  await send({...view, page, foreground: 160, active: 130}); // Cannot move an existing view.
  await send({...view, id: 'd'.repeat(32), foreground: 130, active: 125});
  await send({...view, page, id: 'e'.repeat(32), foreground: 50, active: 30});
  assert.deepEqual(rows('daily_reading'), [
    {day, page: view.page, views: 2, foreground: 281, active: 245, active30: 2, active120: 2},
    {day, page, views: 1, foreground: 50, active: 30, active30: 1, active120: 0}
  ]);
  assert.equal(rows('recent_views').length, 3);
});

test('Beijing midnight gives late packets 15 minutes, then cleanup retains only aggregates for closed days', async t => {
  const {send, time, cleanup, rows} = fixture(t);
  const tomorrow = '2027-01-01';
  assert.equal((await send({...visit, day: tomorrow})).status, 400);
  await send(visit);
  await send(view);
  time('2026-12-31T16:00:00Z');
  await cleanup();
  assert.equal((await send({...visit, day: tomorrow, returning: true})).status, 204);
  assert.equal((await send({...view, day: tomorrow})).status, 204);
  time('2026-12-31T16:14:59.999Z');
  assert.equal((await send(visit)).status, 204);
  assert.equal((await send({...view, foreground: 40, active: 30})).status, 204);
  assert.equal((await send({...visit, day: '2026-12-30'})).status, 400);
  time('2026-12-31T16:15:00Z');
  await cleanup();
  assert.equal((await send(visit)).status, 400);
  assert.equal((await send(view)).status, 400);
  assert.deepEqual(rows('recent_views'), [{...view, day: tomorrow}]);
  assert.deepEqual(rows('recent_visits').map(row => row.day), [tomorrow]);
  assert.deepEqual(rows('daily_visits'), [
    {day, browser_days: 1, returning_days: 0},
    {day: tomorrow, browser_days: 1, returning_days: 1}
  ]);
  assert.deepEqual(rows('daily_reading'), [
    {day, page: view.page, views: 1, foreground: 40, active: 30, active30: 1, active120: 0},
    {day: tomorrow, page: view.page, views: 1, foreground: 1, active: 0, active30: 0, active120: 0}
  ]);
});

test('a failed aggregate write leaves no orphan key or database error in the response', async t => {
  const {send, db, rows} = fixture(t);
  db.exec("CREATE TRIGGER fail BEFORE INSERT ON daily_reading BEGIN SELECT RAISE(ABORT, 'private'); END;");
  const response = await send(view);
  assert.equal(response.status, 503);
  assert.equal(await response.text(), '');
  assert.deepEqual(rows('recent_views'), []);
  db.exec('DROP TRIGGER fail');
  assert.equal((await send(view)).status, 204);
  assert.equal(rows('daily_reading')[0].views, 1);
});
