import {execFileSync} from 'node:child_process';
import {readFileSync} from 'node:fs';
import {discoverSuites} from '../check-browsers.mjs';
import {planChecks} from '../ci-plan.mjs';

const {scripts}=JSON.parse(readFileSync(new URL('../../package.json',import.meta.url),'utf8'));
const suites=discoverSuites(scripts);
const titles={docs:'文档维护',article:'文章与配图',daily:'每日数学',analytics:'阅读统计',support:'读者赞赏',site:'站点维护'};

export function changedPaths(cwd=process.cwd()){
 const paths=(...args)=>execFileSync('git',args,{cwd,encoding:'utf8'}).split('\0').filter(Boolean);
 // Read both diffs so an unstaged reversal cannot hide an indexed change.
 const diff=(...args)=>paths('diff',...args,'--no-renames','--name-only','-z','--');
 return [...new Set([...diff('--cached'),...diff(),...paths('ls-files','--others','--exclude-standard','-z','--')])].sort();
}

function workContext(files,{scope,suites}){
 if(scope==='docs')return 'docs';
 if(files?.some(file=>file.startsWith('content/posts/')))return 'article';
 if(scope==='targeted'){
  if(suites.includes('daily-math'))return 'daily';
  if(suites.includes('analytics'))return 'analytics';
  if(suites.includes('layout')&&suites.includes('cross-browser'))return 'article';
  if(suites.includes('support'))return 'support';
 }
 return 'site';
}

export function projectDecision(files){
 const plan=planChecks({files,suites});
 const context=workContext(files,plan);
 const actions=plan.suites.map(id=>({id,label:`npm run test:${id}`,features:[`suite:${id}`]}));
 return {id:`project/${context}`,domain:'project',context,title:titles[context],actions,scope:plan.scope};
}

export function projectExamples(decision,results){
 if(!Array.isArray(results))throw new TypeError('Expected a browser results array');
 const failed=new Set(results.filter(row=>row?.status==='failed'||row?.status==='timeout').map(row=>row.name));
 return decision.actions.filter(({id})=>failed.has(id)).map(({id})=>({decision,choice:id}));
}
