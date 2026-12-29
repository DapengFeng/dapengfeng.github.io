import test from 'node:test';
import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {mkdtempSync, mkdirSync, readFileSync, rmSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join, resolve} from 'node:path';
import {memory} from '../scripts/heuristics/memory.mjs';
import {readManuscript} from '../scripts/heuristics/manuscript.mjs';
import {reviewCases} from '../scripts/heuristics/review-cases.mjs';
import {forManuscript, principles, stateOf} from '../scripts/heuristics/principles.mjs';

function workspace(t) {
  const root = mkdtempSync(join(tmpdir(), 'hs-author-'));
  t.after(() => rmSync(root,{recursive:true,force:true}));
  return root;
}
const direct = (scope,key='opening') => ({
  mode:'direct', scope, key, rule:'Name the controlling assumption.', check:'Where is the assumption tested?',
});
const choose = (store, post) => forManuscript(store.list(),post).map(r => [r.scope,r.key]);

test('the narrowest active scope wins and an explicit exception can be undone', t => {
  const root = workspace(t);
  const store = principles(root);
  const post = {category:'physics',series:{id:'motion'},slug:'launch'};
  store.learn([direct('all','detail'),direct('technical'),direct('physics'),
    direct('series/motion'),direct('post/launch'),direct('travel','voice')]);
  assert.deepEqual(choose(store,post), [['post/launch','opening'],['all','detail']]);
  assert.deepEqual(choose(store,{category:'physics'}), [['physics','opening'],['all','detail']]);
  assert.deepEqual(choose(store,{category:'math'}), [['technical','opening'],['all','detail']]);
  assert.deepEqual(choose(store,{category:'travel'}), [['travel','voice'],['all','detail']]);
  assert.deepEqual(choose(store,{category:'finance'}), [['all','detail']]);
  store.learn([{mode:'mute',scope:'post/launch',key:'opening'}]);
  assert.deepEqual(choose(store,post), [['all','detail']]);
  store.forget('post/launch','opening');
  assert.equal(choose(principles(root),post)[0][0],'series/motion');
  store.learn([{...direct('series/motion'),rule:'Start with the actual measurement.'}]);
  assert.equal(forManuscript(store.list(),post)[0].rule,'Start with the actual measurement.');
  assert.equal(memory(root).list().length,0);
});

test('indirect corrections require two distinct articles in scope, with no raw sources or draft text kept', t => {
  const root = workspace(t);
  const store = principles(root);
  const match = {category:'physics',series:{id:'motion'},html:'private manuscript'};
  const lookup = source => source === 'other' ? {category:'math'} : match;
  const one = {...direct('series/motion'),mode:'observe',source:'sample-one'};
  const two = {mode:'observe',scope:one.scope,key:one.key,source:'sample-two'};
  store.learn([one,one],lookup);
  assert.equal(store.list()[0].sources.length,1);
  assert.deepEqual(choose(store,match),[]);
  assert.throws(() => store.learn([{...two,source:'other'}],lookup));
  assert.throws(() => store.learn([{...one,scope:'all'}],lookup));
  assert.throws(() => store.learn([{...one,rule:'Different interpretation.'}],lookup));
  store.learn([two],lookup);
  assert.deepEqual(choose(store,match),[['series/motion','opening']]);
  assert.equal(stateOf(store.list()[0]),'多篇确认');
  assert.doesNotMatch(readFileSync(join(root,'writing.json'),'utf8'),/sample-|private manuscript/);
  store.learn([{mode:'mute',scope:one.scope,key:one.key}]);
  assert.throws(() => store.learn([one,two],lookup));
  assert.deepEqual(choose(store,match),[]);
});

test('a scoped trading preference applies to another quantitative article but skips financial reporting', t => {
  const store = principles(workspace(t));
  const scope = 'tag/quantitative-finance';
  const row = {...direct(scope),mode:'observe',source:'kronos-financial-foundation-model'};
  store.learn([row, {mode:'observe',scope,key:row.key,source:'smart-money-concepts'}],readManuscript);
  assert.deepEqual(choose(store,readManuscript('futures-trading-and-arbitrage')), [[scope,row.key]]);
  assert.deepEqual(choose(store,readManuscript('financial-statements-13-insurer-comparison')), []);
  assert.deepEqual(choose(store,{category:'finance',tags:['  QUANTITATIVE   Finance ']}), [[scope,row.key]]);
  assert.throws(() => store.learn([{...row,source:'llm-deployment-roi'}],readManuscript));
});

test('unexpected fields, raw text, bad scope and conflicting changes never partially write a batch', t => {
  const store = principles(workspace(t));
  const valid = direct('systems');
  const lookup = () => ({category:'systems'});
  for (const bad of [null, 'conversation', {prompt:'do not log'}, {rule:'https://example.test'},
    {check:'line\nbreak'},{scope:'post/../../bad'},{key:'../../outside'},{rule:'\u001b[32m'},
    {mode:'observe',source:'a'}]) {
    const row = bad && typeof bad === 'object' ? {...valid,...bad} : bad;
    assert.throws(() => store.learn([valid,row],lookup));
    assert.deepEqual(store.list(),[]);
  }
});

test('compacting independent patches preserves their meaning, source counts, precedence and later edits', t => {
  const root = workspace(t);
  const file = join(root,'writing.json');
  const store = principles(root);
  const entries = [
    direct('all'), {mode:'mute',scope:'series/motion',key:'opening'},
    direct('post/launch'), direct('post/recovery'),
    {...direct('tag/alpha'),mode:'observe',sources:['aaaaaaaaaaaaaaaa']},
    {...direct('tag/beta'),mode:'observe',sources:['bbbbbbbbbbbbbbbb']},
    {...direct('tag/gamma'),check:'What changes at high speed?'},
  ];
  const one = {slug:'launch',category:'physics',series:{id:'motion'}};
  const other = {...one,slug:'unseen'};
  const cases = [one,other,{category:'math',tags:['alpha','beta','gamma']},{category:'travel'}];
  writeFileSync(file,JSON.stringify({version:1,entries}));
  const expected = cases.map(p => forManuscript(store.list(),p));
  const original = readFileSync(file,'utf8');
  assert.deepEqual(store.compact(),{bindings:6,definitions:2});
  const saved = readFileSync(file,'utf8');
  assert.ok(saved.length < original.length);
  assert.equal(JSON.parse(saved).rules.length,1);
  assert.deepEqual(store.list(),entries);
  assert.deepEqual(cases.map(p => forManuscript(store.list(),p)),expected);
  assert.deepEqual(choose(store,other),[]);
  store.compact();
  assert.equal(readFileSync(file,'utf8'),saved);
  store.learn([{...direct('all'),rule:'New general instruction.'}]);
  assert.deepEqual(forManuscript(store.list(),one),[direct('post/launch')]);
  store.forget('post/launch','opening');
  assert.deepEqual(choose(store,one),[]);
  assert.deepEqual(choose(store,{...one,slug:'recovery'}),[['post/recovery','opening']]);
  assert.equal(store.list().filter(r => stateOf(r) === '待验证').length,2);
});

test('the CLI uses previously distilled feedback for a new brief and a bilingual draft, then forgets it', t => {
  const cwd = workspace(t);
  const cli = resolve('scripts/heuristics/cli.mjs');
  const dir = join(cwd,'content/posts');
  mkdirSync(dir,{recursive:true});
  writeFileSync(join(dir,'test-draft.html'),'<script id="article-metadata">{"draft":true,"title":"Draft","category":"physics","series":{"id":"motion"}}</script><body><p data-lang="zh">加速度</p><p data-lang="en">Acceleration</p>');
  const run = (args,input) => {
    const result = spawnSync(process.execPath,[cli,...args],{cwd,input,encoding:'utf8'});
    assert.equal(result.status,0,result.stderr);
    return result.stdout;
  };
  run(['learn'],JSON.stringify([direct('series/motion')]));
  assert.match(run(['writing','physics','--series','motion']),/controlling assumption/);
  const brief = run(['writing','physics']);
  assert.doesNotMatch(brief,/controlling assumption/);
  const review = run(['review','test-draft']);
  const cases = run(['cases','physics']);
  for (const {question,examples} of reviewCases('physics')) {
    for (const text of [brief,review,cases]) assert.ok(text.includes(question));
    for (const [ref] of examples) assert.ok(cases.includes(ref));
  }
  for (const text of [brief,review,cases]) assert.ok(!text.includes(reviewCases('travel')[0].question));
  for (const s of ['Where is the assumption tested?', '加速度', 'Acceleration']) assert.ok(review.includes(s));
  const failure = run(['feedback','test-draft','opening','failure']);
  assert.match(run(['review','test-draft']), /本篇有未解决反馈/);
  assert.equal(run(['feedback','test-draft','opening','failure']),failure);
  run(['feedback','test-draft','opening','reward']);
  const accepted = run(['review','test-draft']);
  assert.doesNotMatch(accepted,/未解决反馈/);
  assert.match(accepted,/获认可 1 篇/);
  assert.match(run(['compress']),/2 条，合并后 1 条/);
  assert.equal(run(['review','test-draft']),accepted);
  assert.match(run(['history']),/失败 1 · 正反馈 1/);
  run(['learn'],JSON.stringify([{...direct('series/motion'),check:'Can we recompute the result?'}]));
  assert.doesNotMatch(run(['review','test-draft']),/获认可/);
  run(['unlearn','series/motion','opening']);
  assert.doesNotMatch(run(['review','test-draft']),/assumption tested/);
});
