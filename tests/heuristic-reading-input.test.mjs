import test from 'node:test';
import assert from 'node:assert/strict';
import {mkdtempSync, readFileSync, readdirSync, rmSync, statSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {DatabaseSync} from 'node:sqlite';
import {closedReadingDay, readReadingWindow, readingStore, validateReadingWindow} from '../scripts/heuristics/reading-input.mjs';

const now = new Date('2028-02-29T16:15:00Z'); // 00:15 on the next Beijing date.
const row = {day:'2028-02-29',page:'0012345678ab',views:3,foreground:151,active:150,active30:2,active120:1};
const sample = {days:7,end:row.day,rows:[row]};

test('reading import selects only two closed intervals from daily article totals', t => {
  const db = new DatabaseSync(':memory:');
  t.after(() => db.close());
  db.exec(readFileSync(new URL('../workers/reading/schema.sql',import.meta.url),'utf8'));
  const insert = db.prepare('INSERT INTO daily_reading VALUES (?,?,?,?,?,?,?)');
  for (const day of ['2028-03-01','2028-02-29','2028-02-28','2028-02-16','2028-02-15','2028-02-14']) {
    insert.run(...Object.values({...row,day}));
  }
  db.exec('PRAGMA query_only = ON');
  const query = sql => {
    assert.doesNotMatch(sql,/recent_|daily_visits|\*|\bid\b/i);
    assert.match(sql,/FROM daily_reading/);
    return [{success:true,results:db.prepare(sql).all()}];
  };
  const earlier = new Date(now.getTime() - 1);
  assert.equal(closedReadingDay(earlier),'2028-02-28');
  assert.equal(closedReadingDay(now),'2028-02-29');
  const read = date => readReadingWindow({days:7,now:date,query}).rows.map(r => r.day);
  assert.deepEqual(read(earlier),['2028-02-15','2028-02-16','2028-02-28']);
  assert.deepEqual(read(now),['2028-02-16','2028-02-28','2028-02-29']);
  for (const [days,start] of [[undefined,'2028-01-01'],[90,'2027-09-03']]) {
    const snapshot = readReadingWindow({days,now,query: sql => {
      assert.ok(sql.includes(start));
      return [{success:true,results:[]}];
    }});
    assert.deepEqual(snapshot,{days:days ?? 30,end:row.day,rows:[]});
  }
});

test('failed, partial or untrusted inputs cannot become an empty or oversized window', () => {
  for (const days of ['7','7; DROP TABLE daily_reading',0,null,8,14,NaN]) {
    assert.throws(() => readReadingWindow({days,now,query:() => assert.fail('unexpected query')}), /90/);
  }
  const success = {success:true,results:[]};
  for (const value of [null,{},[],[success,success],[{success:false,results:[]}],[{success:true}]]) {
    assert.throws(() => readReadingWindow({now,query:() => value}),/D1/);
  }
  for (const patch of [
    {end:'2028-03-01'},{end:'2028-02-30'},{end:'2027-02-29'},{end:NaN},{rows:{}},
    {rows:[row,row]},{rows:Array(20_001)},{returning:1}
  ]) {
    assert.throws(() => validateReadingWindow({...sample,...patch},now),/阅读汇总/);
  }
});

test('a snapshot rejects extra fields, impossible counters and invalid codes and dates', () => {
  for (const patch of [
    {day:'2028-02-15'},{day:'2028-03-01'},{day:'2028-2-20'},{day:'2028-02-31'},
    {page:'abcdefgh1234'},{page:'0123456789abcdef'},{page:123456789012},
    {id:'private-key'},{views:'3'},{views:3.5},{views:0},{views:Number.MAX_SAFE_INTEGER},
    {active:NaN},{active30:-1},{active30:4},{active120:3},{active:149},{active:152},
    {foreground:150},{foreground:3 * 86400 + 1},{active120:0,active30:0,active:88},
    {active120:0,active30:1,active:178,foreground:178},
    {active:86400 + 119 + 30,foreground:86400 + 119 + 30},
  ]) {
    assert.throws(() => validateReadingWindow({...sample,rows:[{...row,...patch}]},now),/阅读汇总/);
  }
  const max = {...row,active:86400+119+29,foreground:3*86400};
  const idle = {...row,active:0,active30:0,active120:0,foreground:3,page:'000000000000'};
  assert.deepEqual(validateReadingWindow({...sample,rows:[max,idle]},now),{...sample,rows:[idle,max]});
});

test('local storage atomically replaces the validated private snapshot and safely clears corrupt data', t => {
  const path = mkdtempSync(join(tmpdir(),'hs-reading-'));
  t.after(() => rmSync(path,{recursive:true,force:true}));
  const directory = join(path,'.heuristics');
  const store = readingStore(directory);
  assert.equal(store.load(now),null);
  store.clear();
  assert.deepEqual(store.save(sample,now),sample);
  const file = join(directory,'reading.json');
  const first = readFileSync(file,'utf8');
  store.save(sample,now);
  assert.equal(readFileSync(file,'utf8'),first);
  assert.deepEqual(store.load(now),sample);
  if (process.platform !== 'win32') {
    assert.equal(statSync(file).mode & 0o077,0);
    assert.equal(statSync(directory).mode & 0o077,0);
  }
  assert.throws(() => store.save({...sample,rows:[row,row]},now));
  assert.equal(readFileSync(file,'utf8'),first);
  store.save({...sample,rows:[]},now);
  assert.deepEqual(store.load(now),{...sample,rows:[]});
  assert.deepEqual(readdirSync(directory),['reading.json']);
  for (const text of ['{private-data',JSON.stringify({...sample,visitor:'private-data'})]) {
    writeFileSync(file,text);
    assert.throws(() => store.load(now),e => !e.message.includes('private-data'));
  }
  store.clear();
  store.clear();
  assert.equal(store.load(now),null);
  assert.deepEqual(readdirSync(directory),[]);
});
