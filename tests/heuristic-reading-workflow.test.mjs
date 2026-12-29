import {test} from 'node:test';
import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {mkdtempSync, mkdirSync, readdirSync, writeFileSync, rmSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {tmpdir} from 'node:os';
import {Readable} from 'node:stream';
import {readingPageId} from '../scripts/reading-config.mjs';
import {readingStore,closedReadingDay} from '../scripts/heuristics/reading-input.mjs';
import {compareRevision, readingCommand, previewReading, readingHints} from '../scripts/heuristics/reading-workflow.mjs';
import {siteRecommender} from '../scripts/heuristics/policy.mjs';

const posts = ['source','a','b','c'].map(slug => ({
  slug,title:'矩阵运算',url:'/blog/' + slug + '.html',category:'math',date:'2020-01-01',minutes:6,tags:['matrix'],
}));
const none = {version:1,moves:[]};
const rules = {version:1,rules:[]};
const now = new Date('2026-11-01T02:00:00Z');
const day = (end, offset) => new Date(Date.parse(end) - offset * 86400000).toISOString().slice(0,10);
const row = (date, slug, hits, deep) => ({
  day:date, page:readingPageId('/blog/' + slug + '.html'), views:50, foreground:12000,
  active:30 * hits + 90 * deep, active30:hits, active120:deep,
});

function sample(end=closedReadingDay(now)) {
  const rows = [];
  for (const n of [0,1,2,7,8,9]) {
    const date = day(end,n);
    rows.push(row(date,'a',6,1),row(date,'b',45,30),row(date,'source',n < 7 ? 5 : 40,3));
  }
  return {days:7,end,rows};
}

function temp(t) {
  const path = mkdtempSync(join(tmpdir(),'hs-owner-'));
  t.after(() => rmSync(path,{force:true,recursive:true}));
  return path;
}

function fixture(t) {
  // Exercise the local-only paths even in isolated CI tests.
  const env = {...process.env};
  delete process.env.CI;
  delete process.env.GITHUB_ACTIONS;
  t.after(() => {
    for (const k of ['CI','GITHUB_ACTIONS']) {
      if (k in env) process.env[k] = env[k];
      else delete process.env[k];
    }
  });
  const store = readingStore(temp(t));
  return {now,store,order:none,load:async () => posts,query:()=>{throw Error('unexpected connection');}};
}

test('sync, editorial prompts, preview, approval and rollback stay separate', async t => {
  const opts = fixture(t), data = sample();
  const lines = await readingCommand(['sync','7'],{...opts,query:() => [{
    success:true, results:[...data.rows,row(data.end,'unmatched',20,10)],
  }]});
  assert.equal(opts.store.load(now).rows.length,data.rows.length);
  assert.match(lines.join('\n'),/确认后运行/);
  assert.match((await readingHints('source',opts)).join(' '),/首段/);
  assert.match((await readingHints(null,opts)).join(' '),/阅读复核 · source/);
  assert.deepEqual(await readingHints('unrelated',opts),[]);
  const preview = previewReading(posts,opts.store.load(now),none,rules);
  const hit = preview.changes.find(c => c.move.source === 'source');
  assert.deepEqual(hit.before,['a','b','c']);
  assert.deepEqual(hit.after,['b','a','c']);
  const show = order => siteRecommender(posts,rules,order)(posts[0]).map(p=>p.slug);
  assert.deepEqual(show(none),hit.before);
  let saved;
  const saveOrder = next => {saved = next;};
  await readingCommand(['apply',hit.id],{...opts,saveOrder});
  assert.deepEqual(saved,{version:1,moves:[{source:'source',promote:'b',over:'a'}]});
  assert.deepEqual(show(saved),hit.after);
  await assert.rejects(readingCommand(['apply',hit.id],{...opts,saveOrder,order:saved}),/重新预览/);
  await readingCommand(['reset','source'],{...opts,saveOrder,order:saved});
  assert.deepEqual(saved,none);
  assert.deepEqual(show(saved),hit.before);
  assert.ok(opts.store.load(now));
});

test('stale, mismatched and malformed evidence cannot apply a proposal or replace good history', async t => {
  const opts = fixture(t);
  const data = sample();
  const first = opts.store.save(data,now);
  const input = raw => Readable.from([raw]);
  for (const raw of ['broken',JSON.stringify({...data,visitor:'private'})]) {
    await assert.rejects(readingCommand(['import'],{...opts,input:input(raw)}));
  }
  await assert.rejects(readingCommand(['sync','2'],opts),/用法/);
  await assert.rejects(readingCommand(['sync'],opts),/unexpected connection/);
  assert.deepEqual(opts.store.load(now), first);
  const hit = previewReading(posts,first,none,rules).changes[0];
  const later = new Date('2026-11-10T02:00:00Z');
  await assert.rejects(readingCommand(['apply',hit.id],{...opts,now:later}),/过期/);
  assert.match((await readingHints('source',{...opts,now:later})).join(),/过期/);
  data.rows[0].foreground++;
  await readingCommand(['import'],{...opts,input:input(JSON.stringify(data))});
  await assert.rejects(readingCommand(['apply',hit.id],opts),/重新预览/);
  await readingCommand(['clear'],opts);
  assert.deepEqual(await readingHints('source',opts),[]);
  await assert.rejects(readingCommand([],opts),/reading sync/);
});

test('an approved swap is independently rechecked when a second pair also qualifies', () => {
  const data = sample();
  const pages = [...posts,{...posts[0],slug:'d',url:'/blog/d.html'}];
  const order = {version:1,moves:[{source:'source',promote:'d',over:'c'}]};
  for (const n of [0,1,2,7,8,9]) {
    const date = day(data.end,n);
    data.rows.push(row(date,'c',6,1),row(date,'d',45,30));
  }
  const approved = previewReading(pages,data,order,rules);
  assert.deepEqual(approved.revisit,[]);
  assert.ok(!approved.changes.some(c => c.move.source === 'source'));
  data.rows = data.rows.filter(r => r.page !== readingPageId('/blog/d.html'));
  const faded = previewReading(pages,data,order,rules);
  assert.deepEqual(faded.revisit,order.moves);
  assert.ok(!faded.changes.some(c => c.move.source === 'source'));
});

test('review compares equal whole weeks, excludes the launch day and never borrows a peer baseline', async t => {
  const opts = fixture(t);
  const end = closedReadingDay(now), date = day(end,10);
  const data = {days:30,end,rows:[row(date,'source',0,0)]};
  for (const offset of [1,2,7]) {
    data.rows.push(row(day(date,offset),'source',10,4),row(day(date,-offset),'source',45,40));
  }
  data.rows.push(row(day(date,-8),'source',0,0));
  opts.store.save(data,now);
  const result = compareRevision(posts[0],data,date);
  assert.equal(result.days,7);
  assert.equal(result.signal.current.views,150);
  assert.equal(result.signal.previous.views,150);
  assert.equal(result.signal.kind,'improved');
  const lines = await readingCommand(['compare','source',date],opts);
  assert.match(lines.join(' '),/保留/);
  for (const bad of ['2026-02-29','2026-10-3',end,day(end,61)]) assert.throws(()=>compareRevision(posts[0],data,bad));
  assert.throws(()=>compareRevision({...posts[0],date},data,date));
});

test('private CLI import augments writing and review but never feeds public logs or author votes', t => {
  const cwd = temp(t), cli = resolve('scripts/heuristics/cli.mjs');
  const dir = join(cwd,'content/posts');
  mkdirSync(dir,{recursive:true});
  writeFileSync(join(dir,'source.html'), '<script id="article-metadata">{"date":"2020-01-01","title":"矩阵","category":"math"}</script><body><p data-lang="zh">矩阵的运算</p><p data-lang="en">Matrix operations</p></body>');
  const env = {...process.env};
  delete env.CI;
  delete env.GITHUB_ACTIONS;
  const run = (args,extra={})=>spawnSync(process.execPath,[cli,...args],{cwd,encoding:'utf8',env,...extra});
  const input = JSON.stringify(sample(closedReadingDay()));
  const imported = run(['reading','import'],{input});
  assert.equal(imported.status,0,imported.stderr);
  assert.match(imported.stdout,/30 秒/);
  for (const mode of ['writing','review']) {
    const out = run([mode,'source']);
    assert.equal(out.status,0,out.stderr);
    assert.match(out.stdout,/阅读观察/);
  }
  assert.deepEqual(readdirSync(join(cwd,'.heuristics')),['reading.json']);
  const ci={env:{...env,CI:'true'}};
  assert.notEqual(run(['reading'],ci).status,0);
  const review = run(['review','source'],ci);
  assert.equal(review.status,0,review.stderr);
  assert.doesNotMatch(review.stdout,/阅读观察|本期|上期/);
});
