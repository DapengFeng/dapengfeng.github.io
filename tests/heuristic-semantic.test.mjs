import test from 'node:test';
import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join, resolve} from 'node:path';
import {feedback} from '../scripts/heuristics/feedback.mjs';
import {forManuscript, principles} from '../scripts/heuristics/principles.mjs';
import {draftingView, semantic, semanticReplay} from '../scripts/heuristics/semantic.mjs';

const draftingText = (...args) => draftingView(...args).text;

const main = {mode:'direct',scope:'all',key:'evidence',
  rule:'每个主要判断都要提供一项可复核的观测依据。',check:'判断对应的观测在哪里？'};
const detail = {mode:'direct',scope:'physics',key:'units',
  rule:'引用实验观测支持判断时，给出物理量的单位。',check:'每个物理量都有单位吗？'};
const extra = {mode:'direct',scope:'tag/impulse',key:'time',
  rule:'用观测值解释冲量时，注明力的作用时长。',check:'力作用了多久？'};
const rows = [main,detail,extra];
const first = {category:'physics',slug:'pulse-one',tags:['impulse']};
const second = {category:'physics',slug:'pulse-two'};
const other = {category:'travel',slug:'coast'};
const posts = [first,second,other];
const core = {scope:main.scope,key:main.key,text:'判断要有观测依据。'};
const units = {scope:detail.scope,key:detail.key,text:'标明单位。'};
const time = {scope:extra.scope,key:extra.key,text:'给出作用时长。'};
const spec = {core,details:[units,time]};

function fixture(t) {
  const root = mkdtempSync(join(tmpdir(),'hs-semantic-'));
  t.after(() => rmSync(root,{recursive:true,force:true}));
  const store = semantic(root);
  const plan = store.preview(spec,rows,posts);
  return {root,store,plan,apply:() => store.apply(plan.token,spec,rows,posts)};
}

test('only a complete pair of selected bindings changes the drafting text', t => {
  const {store,apply} = fixture(t);
  apply();
  const series = {id:'waves'};
  const draft = {...second,series};
  const scoped = [...rows,
    {...detail,scope:'series/waves',mode:'observe',sources:['aaaaaaaaaaaaaaaa']},
    {scope:'post/quiet',key:main.key,mode:'mute'},
    {...detail,scope:'post/override'},
  ];
  const text = (post,rules = scoped) => [...draftingText(forManuscript(rules,post),store.list()).values()];
  assert.deepEqual(text(draft),[units.text,core.text]);
  assert.deepEqual(text({...draft,slug:'quiet'}),[detail.rule]);
  // The post has the same wording and feedback version but a different binding.
  assert.deepEqual(text({...draft,slug:'override'}),[detail.rule,main.rule]);
  assert.deepEqual(text(other),[main.rule]);
  assert.deepEqual(text(first),[time.text,units.text,core.text]);
  assert.deepEqual(text(draft,[main,{...detail,mode:'observe',sources:['aaaaaaaaaaaaaaaa']}]),[main.rule]);
});

test('replay measures actual savings once per manuscript and preserves the original journal on undo', t => {
  const {root,store,plan,apply} = fixture(t);
  const author = principles(root);
  author.learn(rows);
  const before = semanticReplay(rows,posts,[],store.list());
  assert.equal(before.affected,0);
  assert.equal(before.before,before.after);
  assert.deepEqual(before.pairs.map(p => p.count),[2,1,1]);
  assert.deepEqual(plan.examples.find(e => e.row.key === detail.key).slugs,[first.slug,second.slug]);
  assert.equal(apply(),plan.id);
  const file = join(root,'semantic.json');
  const saved = readFileSync(file,'utf8');
  assert.ok(!saved.includes(first.slug) && !saved.includes(detail.check) && !saved.includes(main.rule));
  assert.equal(store.apply(plan.token,{core,details:[time,units]},rows,[...posts].reverse()),plan.id);
  assert.equal(readFileSync(file,'utf8'),saved);
  const report = semanticReplay(author.list(),posts,[],semantic(root).list());
  const affectedBefore = (main.rule+detail.rule).length*2 + extra.rule.length;
  const affectedAfter = (core.text+units.text).length*2 + time.text.length;
  assert.equal(report.affected,2);
  assert.equal(report.before,affectedBefore + main.rule.length);
  assert.equal(report.after,affectedAfter + main.rule.length);
  assert.deepEqual(report.hits.get(plan.id),{articles:2,before:affectedBefore,after:affectedAfter});
  assert.deepEqual(report.pairs,[]);
  store.undo(plan.id);
  assert.deepEqual(author.list(),rows);
  assert.deepEqual(semanticReplay(author.list(),posts,[],store.list()),before);
  assert.throws(() => store.undo(plan.id));
});

test('a failure suspends the affected binding until its own counterexample is resolved', t => {
  const {root,store,apply} = fixture(t);
  const journal = feedback(root);
  apply();
  const text = post => draftingText(forManuscript(rows,post),store.list(),journal.list());
  journal.writing(first,detail,'failure');
  journal.writing(second,detail,'reward');
  assert.equal(text(first).get(detail),detail.rule);
  assert.equal(text(first).get(extra),time.text);
  assert.equal(text(second).get(main),main.rule);
  assert.throws(() => store.preview(spec,rows,posts,journal.list()));
  journal.writing(first,detail,'reward');
  assert.equal(text(second).get(detail),units.text);
  journal.writing(first,main,'failure');
  assert.equal(semanticReplay(rows,posts,journal.list(),store.list()).affected,0);
  assert.equal(journal.list().find(r => r.action === detail.key && r.failures).rewards,1);
});

test('preview cannot authorize changed text, acceptance criteria or a different set of articles', t => {
  const {root,store,plan,apply} = fixture(t);
  const altered = [main,{...detail,check:'换算过程能复核吗？'},extra];
  const moved = [first,{...second,slug:'a-different-post'},other];
  const revised = {core:{...core,text:'检验观测结果。'},details:spec.details};
  assert.throws(() => store.apply(plan.token,revised,rows,posts));
  assert.throws(() => store.apply(plan.token,spec,altered,posts));
  assert.throws(() => store.apply(plan.token,spec,rows,moved));
  const journal = feedback(root);
  journal.writing(first,extra,'failure');
  assert.throws(() => store.apply(plan.token,spec,rows,posts,journal.list()));
  assert.deepEqual(store.list(),[]);
  journal.writing(first,extra,'reward');
  apply();
  assert.equal(draftingText(forManuscript(altered,second),store.list()).get(main),main.rule);
  store.prune(altered);
  assert.equal(store.list()[0].details.length,1);
  assert.equal(draftingText(forManuscript(rows,second),store.list()).get(detail),detail.rule);
  assert.equal(draftingText(forManuscript(altered,first),store.list()).get(extra),time.text);
  store.prune([detail,extra]);
  assert.deepEqual(store.list(),[]);
});

test('invalid, stale, overlapping or unhelpful proposals cannot partially change the store', t => {
  const {store,plan,apply} = fixture(t);
  const preview = (proposal,source = rows,corpus = posts) => store.preview(proposal,source,corpus);
  for (const invalid of [
    null, {...spec,raw:'unrelated input'}, {core,details:[]}, {core,details:[units,units]},
    {core,details:[units,core]}, {core,details:[{...units,source:'article'}]},
    {core,details:[{...units,text:'https://example.org'}]}, {core,details:[{...units,key:'unknown'}]},
    {core,details:[{...units,text:detail.rule}]}, {...spec,core:{...core,text:main.rule.repeat(3)}},
  ]) assert.throws(() => preview(invalid));
  assert.throws(() => preview(spec,rows,[second,other]));
  assert.throws(() => preview(spec,[main,detail,{...extra,mode:'observe',sources:['aaaaaaaaaaaaaaaa']}]));
  assert.throws(() => preview(spec,[main,detail,{mode:'mute',scope:extra.scope,key:extra.key}]));
  apply();
  assert.throws(() => preview({core,details:[units]}));
  assert.deepEqual(store.list(),[plan.group]);
});

test('a corrupt group cannot be overwritten by a subsequent edit', t => {
  const {root,store,plan,apply} = fixture(t);
  const file = join(root,'semantic.json');
  const corrupt = JSON.stringify({version:1,groups:[plan.group,plan.group]});
  writeFileSync(file,corrupt);
  assert.throws(() => store.list());
  assert.throws(apply);
  assert.equal(readFileSync(file,'utf8'),corrupt);
});

test('new feedback can extend an existing core without dropping an earlier exception', t => {
  const {store} = fixture(t);
  const initial = {core,details:[units]};
  const plan = store.preview(initial,rows,posts);
  store.apply(plan.token,initial,rows,posts);
  const replay = semanticReplay(rows,posts,[],store.list());
  assert.equal(replay.pairs.length,1);
  assert.equal(replay.pairs[0].extend,plan.id);
  assert.deepEqual(new Set([replay.pairs[0].left,replay.pairs[0].right]),new Set([main,extra]));
  assert.throws(() => store.apply(plan.token,spec,rows,posts));
  assert.throws(() => store.preview({core,details:[time]},rows,posts));
  assert.throws(() => store.preview({core,details:[{...units,text:'换成秒数。'},time]},rows,posts));
  assert.throws(() => store.preview({core:units,details:[time]},rows,posts));
  assert.deepEqual(store.list(),[plan.group]);
  const extension = store.preview(spec,rows,posts);
  store.apply(extension.token,spec,rows,posts);
  assert.deepEqual(store.list(),[extension.group]);
  assert.throws(() => store.apply(plan.token,initial,rows,posts));
  assert.deepEqual(semanticReplay(rows,posts,[],store.list()).pairs,[]);
});

test('a shared instruction can stand verbatim while the overlapping requirement is folded away', t => {
  const {store} = fixture(t);
  const alias = {...detail,key:'basis',rule:'为每个重要结论列出可复查的观测值。',check:'主要结论的测量依据可复核吗？'};
  const shared = {...core,text:main.rule};
  const alternate = {key:alias.key,scope:alias.scope,covered:true};
  const proposal = {core:shared,details:[alternate]};
  const original = [main,alias];
  const {id,token} = store.preview(proposal,original,posts);
  store.apply(token,proposal,original,posts);
  const view = draftingView(original,store.list());
  assert.equal(view.owners.get(alias),main);
  assert.equal(view.text.get(alias),'');
  assert.equal(view.text.get(main),main.rule);
  assert.equal(draftingView([alias],store.list()).text.get(alias),alias.rule);
  const replay = semanticReplay(original,posts,[],store.list());
  assert.deepEqual(replay.hits.get(id),{articles:2,before:2*(main.rule+alias.rule).length,after:2*main.rule.length});
  for (const bad of [{...alternate,covered:false},{...alternate,text:''},{...units,text:''}]) {
    assert.throws(() => store.preview({core:shared,details:[bad]},original,posts));
  }
  assert.throws(() => store.preview({core:alternate,details:[shared]},original,posts));
});

test('CLI drafting combines labels, review keeps both questions and feedback restores the original', t => {
  const {root} = fixture(t);
  const dir = join(root,'content/posts');
  mkdirSync(dir,{recursive:true});
  writeFileSync(join(dir,'sample.html'),'<script id="article-metadata">{"title":"Sample","date":"2025-01-01","category":"physics"}</script><body><p data-lang="zh">样本</p><p data-lang="en">Sample</p></body>');
  const run = (cmd,data) => {
    const result = spawnSync(process.execPath,[resolve('scripts/heuristics/cli.mjs'),...cmd.split(' ')],
      {cwd:root,input:JSON.stringify(data),encoding:'utf8'});
    assert.equal(result.status,0,result.stderr);
    return result.stdout;
  };
  const alias = {...detail,key:'basis',rule:'为每个重要结论列出可复查的观测值。',check:'主要结论的测量依据可复核吗？'};
  const proposal = {core,details:[{scope:alias.scope,key:alias.key,covered:true}]};
  run('learn',[main,alias]);
  const original = run('writing sample');
  const review = run('review sample');
  const preview = run('semantic preview',proposal);
  const token = preview.match(/apply ([0-9a-f]{16})/)[1];
  assert.equal(run('writing sample'),original);
  const id = run('semantic apply '+token,proposal).match(/[0-9a-f]{16}/)[0];
  const brief = run('writing sample');
  assert.ok(brief.includes('[physics · basis] [all · evidence] '+core.text));
  assert.equal(brief.split(core.text).length,2);
  assert.ok(!brief.includes(alias.rule));
  assert.equal(run('review sample'),review);
  assert.ok(review.includes(main.check) && review.includes(alias.check));
  run('feedback sample basis failure');
  const failed = run('writing sample');
  assert.ok(failed.includes(alias.rule) && failed.includes(main.rule) && !failed.includes(core.text));
  run('feedback sample basis reward');
  assert.ok(run('writing sample').includes(core.text));
  run('semantic undo '+id);
  assert.ok(run('writing sample').includes(alias.rule));
});
