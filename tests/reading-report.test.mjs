import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {DatabaseSync} from 'node:sqlite';
import {readingPageId} from '../scripts/reading-config.mjs';
import {readingReport} from '../scripts/reading-report.mjs';

const now = new Date('2028-02-29T16:00:00Z'); // Midnight, March 1 in Beijing
const posts = [{url: '/blog/a.html', title: '甲文'}, {url: '/blog/b.html', title: '乙文'}];

function fixture(t) {
  const db = new DatabaseSync(':memory:');
  t.after(() => db.close());
  db.exec(readFileSync(new URL('../workers/reading/schema.sql', import.meta.url), 'utf8'));
  function query(sql) {
    db.exec('PRAGMA query_only = ON');
    assert.doesNotMatch(sql, /recent_/);
    return sql.split(';').filter(s => s.trim()).map(statement => ({
      success: true, results: db.prepare(statement).all(),
    }));
  }
  return {db, query, now, loadPosts: async () => posts};
}

test('report uses the requested Beijing calendar days, including today, without inventing ratios', async t => {
  const options = fixture(t);
  for (const [args, start, count] of [
    [['7'], '2028-02-24', 7], [[], '2028-02-01', 30], [['30'], '2028-02-01', 30], [['90'], '2027-12-03', 90],
  ]) {
    const text = await readingReport(args, options);
    assert.ok(text.includes(`${start} 至 2028-03-01`));
    assert.equal(text.match(/^\d{4}-\d\d-\d\d/gm).length, count);
    assert.match(text, /^2028-03-01 +0 +0 +—$/m);
    assert.match(text, /暂无文章阅读记录/);
    assert.doesNotMatch(text, /NaN|Infinity|%/);
  }
  const previous = await readingReport(['7'], {...options, now: new Date(now.getTime() - 1)});
  assert.match(previous, /2028-02-23 至 2028-02-29/);
});

test('read-only queries weight browser-days and views, resolve titles locally and rank by active time', async t => {
  const options = fixture(t);
  const [a, b] = posts.map(post => readingPageId(post.url));
  options.db.exec(`
    INSERT INTO daily_visits VALUES
      ('2028-02-23',100,30), ('2028-02-24',1,1), ('2028-03-01',9,3), ('2028-03-02',50,8);
    INSERT INTO daily_reading VALUES
      ('2028-02-23','${a}',100,400,300,2,1), ('2028-02-24','${a}',2,150,130,1,1),
      ('2028-02-29','${b}',4,600,110,2,0), ('2028-03-01','${a}',1,80,35,1,0),
      ('2028-03-02','${b}',10,500,500,8,1);`);
  const text = await readingReport(['7'], options);
  assert.match(text, /^2028-02-24 +1 +1 +100\.0%$/m);
  assert.match(text, /^2028-03-01 +9 +3 +33\.3%$/m);
  assert.match(text, /^合计 +10 +4 +40\.0%$/m);
  assert.ok(text.indexOf('甲文') < text.indexOf('乙文'));
  assert.match(text, /^ +3 +165 +76\.7 +55\.0 +66\.7% +33\.3% +甲文$/m);
  assert.match(text, /^ +4 +110 +150\.0 +27\.5 +50\.0% +0\.0% +乙文$/m);
  assert.match(text, /^ +7 +275 +118\.6 +39\.3 +57\.1% +14\.3% +合计$/m);
  const unknown = await readingReport(['7'], {...options, loadPosts: async () => []});
  assert.ok(unknown.includes(`未匹配文章（${a}）`));
});

test('invalid CLI arguments stop before querying and failed D1 results never look like empty reports', async () => {
  for (const args of [['0'], ['07'], ['7', '30'], ['7; DELETE FROM daily_visits']]) {
    await assert.rejects(readingReport(args, {query: () => assert.fail('unexpected query')}), /用法/);
  }
  const success = {success: true, results: []};
  for (const result of [null, [success], [success, {success: false, results: []}]]) {
    await assert.rejects(readingReport([], {query: () => result}), /D1 未返回完整/);
  }
});
