import test from 'node:test';
import assert from 'node:assert/strict';
import {curatedRelated, editorial} from '../scripts/editorial-views.mjs';
import {createRelatedRecommender} from '../scripts/related.mjs';
import {createReaderRecommender, readerDecisions} from '../scripts/heuristics/reader.mjs';

const post = (slug, fields = {}) => ({slug, title: '测试', category: 'math', tags: ['FFT'], ...fields});
const ids = actions => actions.map(a => a.id);
const slugs = posts => posts.map(p => p.slug);

function pin(t, source, ...targets) {
  const start = editorial.related.length;
  editorial.related.push(...targets.map(target => ({source, target})));
  t.after(() => editorial.related.splice(start));
}

test('reader candidates preserve relevance, eligibility and independent ranking signals', () => {
  const source = post('source', {series: {id: 'f', part: 2}});
  const next = post('next', {series: {id: 'f', part: 3}, tags: ['fft']});
  const posts = [source, post('other', {category: 'systems'}), next,
    post('draft', {draft: true}), post('archived', {archiveOnly: true})];
  const {decisions, examples} = readerDecisions(posts);
  assert.equal(decisions.length, 3);
  assert.deepEqual(examples, []);
  const [d] = decisions;
  assert.equal(d.id, 'reader/source');
  assert.deepEqual(ids(d.actions), ['next', 'other']);
  for (const feature of ['same-category', 'same-series', 'later-part', 'adjacent-part', 'one-shared-tag']) {
    assert.ok(d.actions[0].features.includes(feature));
  }
  assert.ok(d.actions[1].features.includes('cross-category'));
  assert.deepEqual(readerDecisions([source]), {decisions: [], examples: [], missing:0, alone:0});
});

test('held-out choices never change the automatic pool, features or example order', t => {
  const posts = [post('source'), ...Array.from({length: 12}, (_, i) => post(`target-${String(i).padStart(2, '0')}`))];
  const {locked, ...original} = readerDecisions(posts).decisions[0];
  assert.deepEqual(locked, []);
  pin(t, 'source', 'target-05', 'target-01', 'target-11');
  const {decisions, examples, missing} = readerDecisions(posts);
  assert.equal(missing,1);
  assert.ok(!decisions.some(d => d.id === original.id), 'all slots pinned');
  assert.deepEqual(examples.map(e => e.choice), ['target-01', 'target-05']);
  for (const example of examples) assert.deepEqual(example.decision, original);
  assert.equal(original.actions.length, 10);
  assert.deepEqual(ids(original.actions), slugs(createRelatedRecommender(posts)(posts[0], 10)));
});

test('replay keeps pins first and only reorders available candidates', t => {
  const source = post('source');
  const posts = [source, post('a'), post('b'), post('c'), post('d')];
  pin(t, 'source', 'b');
  const {decisions} = readerDecisions(posts);
  assert.deepEqual(decisions[0].locked, ['b']);
  assert.deepEqual(ids(decisions[0].actions), ['a', 'c', 'd']);
  const original = createRelatedRecommender(posts);
  const fallback = createReaderRecommender(posts);
  const identity = createReaderRecommender(posts, d => d.actions);
  const shown = recommend => slugs(curatedRelated(source, posts, recommend(source)));
  assert.deepEqual(fallback(source), original(source));
  assert.deepEqual(createReaderRecommender(posts, () => null)(source), original(source));
  assert.deepEqual(shown(identity), shown(original));
  const changed = createReaderRecommender(posts, () => ['b', 'source', 'missing', 'd', 'd'].map(id => ({id})));
  assert.deepEqual(shown(changed), ['b', 'd', 'a']);
  assert.deepEqual(readerDecisions([source, posts[2]]).examples, []);
  assert.equal(readerDecisions([source, posts[2]]).alone, 1);
});
