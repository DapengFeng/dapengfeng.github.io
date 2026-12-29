import test from 'node:test';
import assert from 'node:assert/strict';
import {mkdtempSync, readdirSync, readFileSync, rmSync} from 'node:fs';
import {join} from 'node:path';
import {tmpdir} from 'node:os';
import {observation, promote, rank, replay, validatePolicy} from '../scripts/heuristics/kernel.mjs';
import {memory} from '../scripts/heuristics/memory.mjs';

const empty = {version:1, rules:[]};
const rule = {scope:'writing/systems', feature:'review:evidence', lift:1};
const decision = id => ({id, title:'private heading', domain:'writing', context:'systems',
  actions:['mechanism','evidence','code'].map(id => ({id, label:'private copy', features:['review:' + id]}))});
const sample = (id,choice='evidence') => observation({decision:decision(id), choice});
const dataset = () => Array.from({length:4}, (_,i) => sample(i)).sort((a,b) => a.group.localeCompare(b.group));
const ids = actions => actions.map(a => a.id);

test('a scoped rule only moves eligible actions by the selected lift and preserves ties', () => {
  const d = decision('source');
  const original = ids(d.actions);
  assert.deepEqual(ids(rank(d, [rule])), ['evidence','mechanism','code']);
  assert.deepEqual(ids(rank(d, [{...rule, feature:'review:code'}])), ['mechanism','code','evidence']);
  assert.deepEqual(ids(rank({...d,context:'math'}, [rule])), original);
  assert.deepEqual(ids(d.actions), original);
  assert.throws(() => sample(1,'invented'), /candidates/);
  for (const rules of [[rule,rule], [{...rule,lift:4}], [{...rule,feature:'"'}],
    [{...rule,query:'private'}], [{...rule,scope:'unsupported/test'}]]) {
    assert.throws(() => validatePolicy({version:1,rules}), /Invalid/);
  }
});

test('replay isolates sources, requires holdout gain and rejects stale promotions', () => {
  const rows = dataset();
  const [winner] = replay(empty, rows);
  assert.deepEqual(winner.rule,rule);
  assert.equal(winner.eligible,true);
  assert.deepEqual([winner.fit.sources,winner.before.sources], [3,1]);
  assert.deepEqual([winner.baseline.mrr,winner.fit.mrr,winner.before.mrr,winner.after.mrr], [0.5,1,0.5,1]);
  const next = promote(empty,rows,winner.id);
  assert.deepEqual(next.rules,[rule]);
  assert.equal(replay(next,rows)[0].eligible,false);
  assert.equal(replay(next,rows)[0].audit.regressions,0);
  assert.equal(replay(next,[sample('new','mechanism')])[0].audit.regressions,1);
  assert.equal(replay(next,[])[0].sources,0);
  assert.deepEqual(empty.rules,[]);
  assert.throws(() => promote(next,rows,winner.id), /No eligible/);
  assert.throws(() => promote(empty,[...rows,sample(5)],winner.id), /No eligible/);
  assert.throws(() => promote(empty,rows,winner.id,[decision('unseen')]), /No eligible/);
  assert.equal(replay(empty,[rows[0],rows[0],rows[1]])[0].eligible,false);
});

test('one regression blocks an otherwise beneficial rule, even with several labels per source', () => {
  const rows = dataset();
  rows.push({...rows[0],choice:'mechanism'});
  const [report] = replay(empty,rows);
  assert.equal(report.fit.sources,3);
  assert.equal(report.after.sources,1);
  assert.equal(report.after.regressions,1);
  assert.equal(report.eligible,false);
  assert.throws(() => promote(empty,rows,report.id), /No eligible/);
  const neutral = dataset();
  neutral[0].choice = 'code';
  assert.equal(replay(empty,neutral)[0].eligible,false);
});

test('memory deduplicates, replaces, checks candidate snapshots and forgets locally', t => {
  const root = mkdtempSync(join(tmpdir(),'heuristic-memory-'));
  t.after(() => rmSync(root,{recursive:true,force:true}));
  const d = decision('sensitive query');
  const store = memory(root);
  const key = store.remember(d,['code','code']);
  assert.equal(store.remember(d,['code']),key);
  assert.equal(memory(root).list().length,1);
  assert.deepEqual(readdirSync(root),[key + '.json']);
  assert.doesNotMatch(readFileSync(join(root,key+'.json'),'utf8'), /private|sensitive|query/);
  assert.deepEqual(ids(store.order(d,[])), ['code','mechanism','evidence']);
  assert.deepEqual(store.order({...d,context:'finance'},[]),d.actions);
  const changed = {...d,actions:d.actions.toReversed()};
  assert.deepEqual(store.order(changed,[rule]), rank(changed,[rule]));
  store.remember(d,['mechanism']);
  assert.deepEqual(ids(store.order(d,[rule])),ids(d.actions));
  assert.throws(() => store.remember(d,['missing']), /candidates/);
  assert.throws(() => store.forget('../sibling'), /Invalid/);
  store.forget(key);
  assert.deepEqual(store.list(),[]);
  assert.deepEqual(store.order(d,[rule]),rank(d,[rule]));
});
