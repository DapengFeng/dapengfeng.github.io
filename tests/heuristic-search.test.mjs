import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {runInNewContext} from 'node:vm';
import {rank} from '../scripts/heuristics/kernel.mjs';
import {searchAttributes} from '../scripts/heuristics/policy.mjs';
import {searchDecision} from '../scripts/heuristics/search.mjs';

// Exercise the real input handler, including its tokenization, tie-break and result limit.
const site = readFileSync(new URL('../src/scripts/site.js', import.meta.url), 'utf8');
async function siteResults(index, value, dataset = {}) {
  let onInput, finished;
  const input = {value, dataset, addEventListener(type, fn) { if (type === 'input') onInput = fn; }};
  const results = {};
  const nodes = {'#global-search': input, '.search-results': results};
  runInNewContext(site, {
    document: {
      documentElement: {dataset: {}}, addEventListener() {},
      querySelector: selector => nodes[selector], querySelectorAll: () => [],
    },
    window: {dispatchEvent() {}}, navigator: {}, scrollY: 0, CustomEvent: class {},
    fetch: async url => ({ok: url === '/search-index.json', json: () => index}),
    clearTimeout() {}, setTimeout(fn) { finished = fn(); },
  });
  onInput();
  await finished;
  assert.doesNotMatch(results.innerHTML, /Search could not load/);
  return Array.from(results.innerHTML.matchAll(/class="search-result" href="([^"]+)"/g), m => m[1]);
}

const index = [
  {url: '/article/', title: '信号笔记', titleEn: 'Signal notes', searchTextZh: '采样', searchTextEn: 'sampling'},
  {url: '/series/', title: '教程', tags: ['signal', 'sampling'], searchText: '采样'},
  {url: '/math/', title: '信号采样', titleEn: 'Signal sampling', tags: ['sampling']},
  {url: '/note/', title: '笔记', description: '采样', descriptionEn: 'sampling signal'},
  ...Array.from({length: 14}, (_, i) => ({url: `/tie/${i}/`, title: 'Tie', searchText: 'sampling'})),
];

test('local top ten follow the site search across fields, languages, ties and missing tokens', async () => {
  const before = structuredClone(index);
  for (const query of ['  SaMPLING ', 'SIGNAL\tsampling', 'signal signal sampling', '信号', '采样 signal', 'sampling missing', '']) {
    const online = await siteResults(index, query);
    assert.deepEqual(searchDecision(index, query).actions.map(a => a.id), online.slice(0, 10));
  }
  assert.equal(searchDecision(index, 'sampling').actions.length, 10);
  assert.deepEqual(index, before);
});

test('features identify the highest-weight field per token and labels follow query language', () => {
  const {context, actions} = searchDecision(index, 'signal sampling');
  assert.equal(context, 'en');
  assert.deepEqual(searchDecision(index,'sampling signal'), searchDecision(index,'signal sampling'));
  assert.equal(searchDecision(index,'sampling signal sampling').id, searchDecision(index,'signal sampling').id);
  assert.deepEqual(actions, [
    {id: '/math/', label: 'Signal sampling', features: ['title-match']},
    {id: '/series/', label: '教程', features: ['tag-match']},
    {id: '/article/', label: 'Signal notes', features: ['title-match', 'body-match']},
    {id: '/note/', label: '笔记', features: ['description-match']},
  ]);
  const mixed = searchDecision(index, '采样 signal');
  assert.equal(mixed.context, 'zh');
  assert.equal(mixed.actions[0].label, '信号采样');
});

test('decisions contain a stable digest and public labels, never the query or body text', () => {
  const records = [{url: '/example/', title: 'Example', searchText: 'private-marker another-token'}];
  const decision = searchDecision(records, 'private-marker another-token');
  assert.equal(decision.domain, 'search');
  assert.equal(decision.title, '站内搜索');
  assert.match(decision.id, /^search\/[a-f0-9]{64}$/);
  assert.deepEqual(searchDecision(records, '  PRIVATE-marker    another-token  '), decision);
  assert.notEqual(searchDecision(records, 'private-marker').id, decision.id);
  assert.doesNotMatch(JSON.stringify(decision), /private-marker|another-token/i);
});

test('approved search priorities match replay and never substitute an ineligible result', async () => {
  const rules = [{scope:'search/en', feature:'body-match', lift:3}];
  const attrs = searchAttributes({version:1, rules});
  assert.equal(attrs, ' data-rank-en="body-match:3"');
  const dataset = {rankEn:'body-match:3'};
  const baseline = await siteResults(index, 'sampling');
  const active = await siteResults(index, 'sampling', dataset);
  assert.notDeepEqual(active, baseline);
  assert.deepEqual(active.slice(0,10), rank(searchDecision(index, 'sampling'), rules).map(a => a.id));
  assert.deepEqual(active.slice(10), baseline.slice(10));
  assert.deepEqual(await siteResults(index, '采样', dataset), await siteResults(index, '采样'));
  assert.deepEqual(await siteResults(index, 'sampling missing', dataset), []);
});
