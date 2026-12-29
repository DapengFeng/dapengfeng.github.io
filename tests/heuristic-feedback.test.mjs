import test from 'node:test';
import assert from 'node:assert/strict';
import {mkdtempSync, readFileSync, rmSync, statSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {feedback, writingVersion} from '../scripts/heuristics/feedback.mjs';
import {digest} from '../scripts/heuristics/kernel.mjs';
import {memory} from '../scripts/heuristics/memory.mjs';

function fixture(t) {
  const root = mkdtempSync(join(tmpdir(),'hs-feedback-'));
  t.after(() => rmSync(root,{recursive:true,force:true}));
  const file = join(root,'feedback.json');
  return {store:feedback(root),root,file,text:() => readFileSync(file,'utf8')};
}

const decision = {domain:'project',context:'article',actions:[{id:'browser'},{id:'layout'}]};
const origin = ['private head','article'];
const result = status => [{name:'browser',status,error:'private failure log',durationMs:999}];
const post = {slug:'private-draft',title:'private title',html:'private HTML'};
const rule = {key:'opening',scope:'post/private-draft',rule:'private rule',check:'private check'};

test('only planned checks are logged, preserving recovery and treating timeouts separately', t => {
  const {store,text} = fixture(t);
  assert.deepEqual(store.list(),[]);
  const [id] = store.checks(decision,origin,[...result('failed'),{name:'layout',status:'cancelled'},
    {name:'unplanned',status:'passed'},null]);
  store.checks(decision,origin,result('failed'));
  store.checks(decision,origin,result('timeout'));
  store.checks(decision,origin,result('passed'));
  const [row] = store.list();
  assert.equal(row.id,id);
  assert.equal(row.scope,'project/article');
  assert.equal(row.source,digest(['project',origin]));
  assert.deepEqual([row.action,row.last,row.failures,row.timeouts,row.rewards],['browser','reward',1,1,1]);
  store.checks(decision,['another commit','article'],result('failed'));
  store.checks(decision,origin,[{name:'layout',status:'timeout'}]);
  assert.equal(store.list().length,3);
  assert.doesNotMatch(text(),/private|unplanned|durationMs/);
});

test('writing feedback follows the article and meaning, independent of scope changes', t => {
  const {store,text} = fixture(t);
  const id = store.writing(post,rule,'failure');
  assert.equal(store.writing(post,{...rule,scope:'technical'},'failure'),id);
  store.writing(post,{...rule,scope:'technical'},'reward');
  const [row] = store.list();
  assert.equal(row.action,'opening');
  assert.equal(row.version,writingVersion(rule));
  assert.equal(row.source,digest(['post',post.slug]));
  assert.deepEqual([row.last,row.failures,row.rewards],['reward',1,1]);
  assert.notEqual(store.writing(post,{...rule,check:'revised check'},'failure'),id);
  assert.notEqual(store.writing({slug:'other'},{...rule,scope:'technical'},'failure'),id);
  assert.equal(store.list().length,3);
  assert.doesNotMatch(text(),/private|revised check/);
});

test('one preference per source retains only the latest vote and never includes raw queries or choices', t => {
  const {store,text} = fixture(t);
  const search = {domain:'search',context:'en',id:'private origin',title:'private query',
    actions:[{id:'/blog/private-a'},{id:'/blog/private-b'}]};
  const id = store.preference(search,search.id,'/blog/private-a');
  store.preference(search,search.id,'/blog/private-b');
  store.preference(search,search.id,'/blog/private-b');
  const [row] = store.list();
  assert.deepEqual([row.kind,row.scope,row.action,row.version,row.rewards],
    ['preference','search/en','preferred',digest('/blog/private-b'),1]);
  assert.doesNotMatch(text(),/private|blog/);
  assert.throws(() => store.preference(search,search.id,'missing'));
  store.forget(id);
  assert.deepEqual(store.list(),[]);
  assert.throws(() => store.forget(id));
});

test('compaction preserves replay, idempotent retries and subsequent state transitions', t => {
  const {store,file,root,text} = fixture(t);
  assert.deepEqual(store.compact(),{before:0,after:0});
  store.writing(post,rule,'failure');
  store.checks(decision,origin,result('failed'));
  store.writing(post,rule,'reward');
  store.checks(decision,origin,result('passed'));
  const before = store.list();
  const size = statSync(file).size;
  assert.deepEqual(store.compact(),{before:4,after:2});
  assert.ok(statSync(file).size < size);
  assert.deepEqual(feedback(root).list(),before);
  const snapshot = text();
  assert.deepEqual(store.compact(),{before:2,after:2});
  store.writing(post,rule,'reward');
  assert.equal(text(),snapshot);
  store.writing(post,rule,'failure');
  assert.deepEqual(store.list()[0],{...before[0],failures:2,last:'failure'});
  store.forget(before[0].id);
  assert.deepEqual(store.list(),[before[1]]);
});

test('automatic compaction bounds redundant updates without counting retries as votes', t => {
  const {store,text} = fixture(t);
  for (let i=0; i<70; i++) {
    const outcome = i%2 ? 'reward' : 'failure';
    store.writing(post,rule,outcome);
    store.writing(post,rule,outcome);
  }
  assert.ok(JSON.parse(text()).events.length <= 32);
  const [row] = store.list();
  assert.deepEqual([row.rewards,row.failures,row.last],[35,35,'reward']);
});

test('retry priorities yield to explicit choices and do not make training observations', t => {
  const {root} = fixture(t);
  const local = memory(root);
  const d = {...decision,actions:decision.actions.map(a => ({...a,features:['suite:'+a.id]}))};
  const failed = new Set(['layout']);
  assert.equal(local.order(d,[],origin,failed)[0].id,'layout');
  assert.equal(local.order(d,[],origin)[0].id,'browser');
  assert.deepEqual(local.list(),[]);
  local.remember(d,['browser'],origin);
  assert.equal(local.order(d,[],origin,failed)[0].id,'browser');
});

test('invalid outcomes, corrupt files and simultaneous writers cannot clobber stored feedback', t => {
  const {store,file,text} = fixture(t);
  store.writing(post,rule,'reward');
  const snapshot = text();
  assert.throws(() => store.writing(post,rule,'timeout'));
  assert.throws(() => store.writing(post,{...rule,key:'private@email'},'failure'));
  writeFileSync(file+'.lock','');
  assert.throws(() => store.writing(post,rule,'failure'),{code:'EEXIST'});
  assert.equal(text(),snapshot);
  rmSync(file+'.lock');
  for (const corrupt of ['not json', '{"version":3,"events":[]}', snapshot.replace('"failures":0','"failures":-1')]) {
    writeFileSync(file,corrupt);
    assert.throws(() => store.compact(),/Invalid/);
    assert.throws(() => store.writing(post,rule,'reward'),/Invalid/);
    assert.equal(text(),corrupt);
  }
});
