import test from 'node:test';
import assert from 'node:assert/strict';
import {readingPageId} from '../scripts/reading-config.mjs';
import {eligible, rateInterval, readingSignals} from '../scripts/heuristics/reading-signals.mjs';

const post = (slug, extra = {}) => ({slug, url:'/blog/' + slug + '.html', category:'systems', minutesZh:6, ...extra});
const article = post('a');
const date = n => '2026-12-' + String(n).padStart(2, '0');
function row(p, n, views, active30, active120) {
  const active = 30 * active30 + 90 * active120;
  return {page:readingPageId(p.url), day:date(n), views, foreground:active + views, active, active30, active120};
}
const period = (p, days, ...counts) => days.map(day => row(p, day, ...counts));
const previous = [2, 5, 8], current = [9, 12, 15];
const snapshot = rows => ({days:7, end:date(15), rows});
const compare = (old, recent, p = article) => readingSignals([p], snapshot([
  ...period(p, previous, ...old), ...period(p, current, ...recent),
])).get(p.slug);

test('the Wilson bounds handle an empty denominator and extreme proportions', () => {
  assert.deepEqual(rateInterval(0, 0), [0, 1]);
  assert.equal(rateInterval(0, 20)[0], 0);
  assert.equal(rateInterval(20, 20)[1], 1);
  const [a, b] = rateInterval(10, 20);
  assert.ok(Math.abs(a - 0.2993) < 0.0001);
  assert.ok(Math.abs(b - 0.7007) < 0.0001);
});

test('each denominator needs its own volume, dates and protection from one-day spikes', () => {
  const base = {views:20, dates:3, peakViews:10, active30:19, dates30:3, peak30:9};
  assert.ok(eligible(base));
  for (const overrides of [{views:19}, {dates:2}, {peakViews:11}]) assert.ok(!eligible({...base,...overrides}));
  assert.ok(!eligible(base, 'depth'));
  const strong = {...base, views:100, active30:20};
  assert.ok(eligible(strong, 'depth'));
  assert.ok(!eligible({...strong, dates30:2}, 'depth'));
  assert.ok(!eligible({...strong, peak30:11}, 'depth'));
});

test('closed periods count only eligible pages and dates on or after first publication', () => {
  const posts = [article, post('new', {date:date(8)}), post('empty'), post('draft', {draft:true}),
    post('old', {archiveOnly:true}), post('hidden', {archived:true}), post('future', {date:date(16)})];
  const data = snapshot([...posts, post('other')].filter(p => p.slug !== 'empty')
    .flatMap(p => period(p, [1,2,8,9,15,16], 10,5,1)));
  const original = structuredClone(data);
  const result = readingSignals(posts, data);
  assert.deepEqual([...result.keys()], ['a', 'new', 'empty']);
  const a = result.get('a');
  assert.equal(a.previous.views, 20);
  assert.deepEqual(a.current, {views:20, active30:10, active120:2, active:480, foreground:500,
    dates:2, dates30:2, peak30:5, peakViews:10});
  assert.equal(result.get('new').previous.views, 10);
  assert.equal(a.kind, 'insufficient');
  assert.equal(a.advice, null);
  assert.deepEqual(original, data);
  assert.equal(result.get('empty').current.views, 0);
});

test('a before/after comparison can exclude the edit day without losing its earliest control day', () => {
  const data = snapshot(period(article, [1,7,8,9,15], 10,5,3));
  data.rows.push(row(article, 3,20,10,1));
  const result = readingSignals([article], data, {previousEnd:date(7)}).get('a');
  assert.equal(result.previous.views, 40);
  assert.equal(result.current.views, 20);
  assert.throws(() => readingSignals([article], data, {previousEnd:date(9)}), /重叠/);
});

test('distinguishes early activity from sustained activity, and never assumes where a reader stopped', () => {
  const entry = compare([20,19,10], [20,2,1]);
  assert.equal(entry.reference, 'previous');
  assert.equal(entry.kind, 'entry');
  assert.equal(entry.priority, 3);
  assert.match(entry.advice, /首段/);
  // The absolute count reaching 120 s is unchanged but the conditional rate falls from 90% to 22.5%.
  const mix = compare([50,10,9], [50,40,9]);
  assert.equal(mix.kind, 'mix');
  assert.match(mix.advice, /分母.*暂不改稿/);
  const depth = compare([50,40,30], [50,40,9]);
  assert.equal(depth.kind, 'depth');
  assert.match(depth.advice, /30 秒.*120 秒/);
  assert.equal(depth.priority, 2);
  const improved = compare([20,15,1], [20,15,13]);
  assert.equal(improved.kind, 'improved');
  assert.equal(improved.metric, 'depth');
  assert.match(improved.advice, /保留/);
  const trip = post('trip',{category:'travel'});
  assert.match(compare([20,19,10], [20,2,1], trip).advice, /现场.*节奏/);
  assert.match(compare([50,40,30], [50,40,9], trip).advice, /图文.*保留原有叙事顺序/);
});

test('weak or concentrated changes and short pieces give no unwarranted revision prompt', () => {
  for (const result of [
    compare([20,10,5], [20,8,4]), // intervals overlap
    compare([10000,5000,0], [10000,4200,0]), // under 10 percentage points
    compare([20,6,6], [20,6,0]), // conditional sample too small
    compare([20,18,15], [20,18,0], post('short', {minutesZh:2})),
    compare([20,18,15], [20,18,0], post('short-en', {minutesEn:2})),
  ]) {
    assert.equal(result.kind, 'stable');
    assert.equal(result.advice, null);
  }
  const concentrated = snapshot([
    ...period(article, previous, 50,20,18),
    row(article, 9,50,25,0), row(article, 12,50,10,0), row(article, 15,50,10,0),
  ]);
  assert.equal(readingSignals([article], concentrated).get('a').advice, null);
  concentrated.rows.push(row(article, 11,1000,0,0));
  assert.equal(readingSignals([article], concentrated).get('a').kind, 'insufficient');
});

test('peer comparisons exclude the subject, off-topic and much longer articles and protect against traffic imbalance', () => {
  const b = post('b', {minutesZh:9}), c = post('c');
  const d = post('d', {minutesZh:10}), e = post('e', {category:'math'});
  const f = post('f', {minutesEn:10});
  const posts = [article,b,c,d,e,f];
  const data = snapshot([
    ...period(article, current, 20,2,0),
    ...[b,d,e,f].flatMap(p => period(p, current, 1000,950,700)),
  ]);
  assert.equal(readingSignals(posts, data).get('a').reference, null);
  const agree = snapshot([...data.rows, ...period(c,current,20,18,15)]);
  const result = readingSignals(posts, agree).get('a');
  assert.equal(result.reference, 'peers');
  assert.equal(result.peerCount, 2);
  assert.equal(result.basis.views, 3 * 1020);
  assert.equal(result.basis.dates, 3);
  assert.equal(result.kind, 'entry');
  const disagree = snapshot([...data.rows, ...period(c,current,20,2,0)]);
  assert.equal(readingSignals(posts, disagree).get('a').advice, null);
  const own = snapshot([...agree.rows, ...period(article,previous,20,2,0)]);
  assert.equal(readingSignals(posts, own).get('a').reference, 'previous');
  assert.equal(readingSignals(posts, own).get('a').advice, null);
  const ahead = snapshot([...period(article,current,20,19,16),
    ...[b,c].flatMap(p => period(p,current,20,1,0))]);
  assert.equal(readingSignals(posts, ahead).get('a').kind, 'stable');
});
