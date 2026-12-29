import test from 'node:test';
import assert from 'node:assert/strict';
import {categories} from '../scripts/config.mjs';
import {load} from 'cheerio';
import {readManuscript} from '../scripts/heuristics/manuscript.mjs';
import {reviewCases} from '../scripts/heuristics/review-cases.mjs';
import {writingBrief, writingDecisions} from '../scripts/heuristics/writing.mjs';

const ids = decision => decision.actions.map(action => action.id);

test('each recurring review question points to distinct published manuscripts and existing sections', () => {
  const checks = reviewCases();
  assert.equal(new Set(checks.map(c => c.question)).size, checks.length);
  assert.deepEqual(new Set(checks.flatMap(c => c.categories)), new Set(categories.map(c => c.id)));
  for (const {categories: scope, examples, question} of checks) {
    const sources = new Set();
    for (const [ref, note] of examples) {
      assert.match(ref, /^[a-z0-9_-]+#[a-z0-9_-]+$/);
      const [slug, id] = ref.split('#');
      const post = readManuscript(slug);
      assert.ok(!post.draft && scope.includes(post.category), ref);
      assert.equal(load(post.html)('#' + id).length, 1, ref);
      assert.ok(note.trim(), ref);
      sources.add(slug);
    }
    assert.ok(sources.size >= 2, question);
  }
  assert.throws(() => reviewCases('constructor'), /未知文章分类/);
});

test('new writing briefs accept only site categories and keep distinct review priorities', () => {
  for (const {id} of categories) {
    const brief = writingBrief(id);
    assert.equal(brief.id, `writing/brief-${id}`);
    assert.equal(brief.domain, 'writing');
    assert.equal(brief.context, id);
    assert.ok(brief.actions.length >= 2);
    assert.equal(new Set(ids(brief)).size, brief.actions.length);
    for (const action of brief.actions) assert.deepEqual(action.features, [`review:${action.id}`]);
  }
  assert.throws(() => writingBrief('constructor'), RangeError);
  assert.throws(() => writingBrief('personal-preference'), RangeError);
  assert.match(writingBrief('systems').actions[0].label, /开头.*定义.*边界/);
  assert.deepEqual(ids(writingBrief('travel')), ['photos', 'observation']);
  assert.equal(ids(writingBrief('benchmark'))[0], 'measurement');
});

test('writing reviews use public headings and structure without changing posts or future briefs', () => {
  const post = Object.freeze({
    slug: 'dispatch', title: '算子调度', category: 'systems',
    headings: [{level: 2, titleZh: '如何选择内核'}],
    hasCode: true, hasReadingDemos: true, series: {part: 2},
  });
  const [decision] = writingDecisions([post]);
  assert.equal(decision.id, 'writing/dispatch');
  assert.equal(decision.title, post.title);
  assert.equal(decision.context, 'systems');
  assert.match(decision.actions[0].label, /如何选择内核/);
  assert.deepEqual(ids(decision), ['mechanism', 'evidence', 'code', 'demo', 'continuity']);
  assert.deepEqual(writingDecisions([{...post, minutes: 120}]), [decision]);
  assert.doesNotMatch(writingBrief('systems').actions[0].label, /如何选择内核/);
  assert.deepEqual(ids(writingBrief('systems')), ['mechanism', 'evidence']);
  const [journal] = writingDecisions([{...post,category:'travel'}]);
  assert.deepEqual(ids(journal), ['photos','observation']);
});

test('a financial article stays in its category even with code', () => {
  const [decision] = writingDecisions([{
    slug: 'returns', title: '回报', category: 'finance', hasCode: true, series: {part: 1},
  }]);
  assert.deepEqual(ids(decision), ['scope', 'assumptions', 'code']);
});
