import test from 'node:test';
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {mkdtempSync,readFileSync,rmSync,writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {discoverSuites} from '../scripts/check-browsers.mjs';
import {planChecks} from '../scripts/ci-plan.mjs';
import {changedPaths,projectDecision,projectExamples} from '../scripts/heuristics/project.mjs';

const {scripts}=JSON.parse(readFileSync(new URL('../package.json',import.meta.url),'utf8'));
const suites=discoverSuites(scripts);

test('local changes include both diffs, both rename paths and only non-ignored untracked files',t=>{
 const cwd=mkdtempSync(join(tmpdir(),'feng-project-'));
 t.after(()=>rmSync(cwd,{recursive:true,force:true}));
 const git=(...args)=>execFileSync('git',args,{cwd});
 const write=(file,value)=>writeFileSync(join(cwd,file),value);
 git('init','-q');
 write('.gitignore','ignored.txt\n');
 for(const file of ['old.txt','staged.txt','working.txt'])write(file,file);
 git('add','.');
 git('-c','user.name=Fixture','-c','user.email=fixture@example.invalid','commit','-qm','base');
 assert.deepEqual(changedPaths(cwd),[]);
 git('mv','old.txt','new name.txt');
 write('staged.txt','indexed');
 git('add','staged.txt');
 write('staged.txt','staged.txt');
 write('working.txt','edit');
 write('ignored.txt','ignored');
 write('untracked\nname.txt','new');
 assert.deepEqual(changedPaths(cwd),['new name.txt','old.txt','staged.txt','untracked\nname.txt','working.txt']);
});

test('decisions keep the exact CI selection and order without retaining paths or fallback reasons',()=>{
 for(const [files,context] of [
  [null,'site'],[[],'site'],[['docs/development/testing.md'],'docs'],
  [['content/posts/human-visual-system.html'],'article'],[['content/assets/vision/eye.webp'],'article'],
  [['content/posts/private-draft.html'],'article'],[['src/scripts/analytics.js'],'analytics'],
  [['src/scripts/support.js'],'support'],[['src/scripts/daily-math.js'],'daily'],
  [['docs/README.md','src/scripts/analytics.js','src/scripts/support.js'],'analytics'],
  [['unmapped/private-filename'],'site']
 ]){
  const decision=projectDecision(files);
  const plan=planChecks({files,suites});
  assert.equal(decision.id,`project/${context}`);
  assert.equal(decision.domain,'project');
  assert.equal(decision.context,context);
  assert.match(decision.title,/\p{Script=Han}/u);
  assert.equal(decision.scope,plan.scope);
  assert.deepEqual(decision.actions,plan.suites.map(id=>({id,label:`npm run test:${id}`,features:[`suite:${id}`]})));
  for(const file of files??[])assert.ok(!JSON.stringify(decision).includes(file));
 }
});

test('explicit browser results teach each failed or timed out planned suite once in plan order',()=>{
 const decision=projectDecision(['src/scripts/analytics.js']);
 const results=[
  {name:'analytics',status:'timeout'},{name:'analytics',status:'failed'},
  {name:'reading',status:'passed'},{name:'language',status:'cancelled'},
  {name:'browser',status:'failed'},{name:'sharing',status:'failed'},
  {name:'unknown',status:'timeout'},{name:'language',status:'unknown'},null
 ];
 assert.deepEqual(projectExamples(decision,results),[{decision,choice:'browser'},{decision,choice:'analytics'}]);
 assert.deepEqual(projectExamples(decision,[]),[]);
 assert.deepEqual(projectExamples(projectDecision(['AGENTS.md']),results),[]);
 assert.throws(()=>projectExamples(decision,'results.json'),TypeError);
});
