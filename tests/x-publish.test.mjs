import test from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {spawnSync} from 'node:child_process';
import {additions,draft,prepare,summary} from '../scripts/x-publish.mjs';
import {site} from '../scripts/config.mjs';

const old={kind:'article',date:'2026-10-01',url:'/blog/old.html',title:'旧文章'};
const note={...old,date:'2026-12-20',category:'math',url:'/blog/new.html',title:'曲线 A & B (1 + 2)',description:'斜率怎样变化？'};
const paper={kind:'publication',date:'2026',url:'/publications/new/',title:'New paper',description:'机器人怎么认路？'};
const previousPaper={...paper,title:'Earlier paper',url:'/publications/earlier/'};
const math={kind:'math',date:'2026-12-20',url:'/math/2026-12-20/',title:'今日数学'};
const initial=[old,previousPaper,math];
const intents=md=>Array.from(md.matchAll(/\]\((https:\/\/x\.com\/intent\/tweet\?[^)\n]+)\)/g),m=>new URL(m[1]));

test('drafts stay outside the Pages archive and are fetched only after deployment succeeds',async()=>{
  const checks=await readFile('.github/workflows/checks.yml','utf8');
  const workflow=await readFile('.github/workflows/deploy.yml','utf8');
  assert.match(checks,/prepare_x_drafts:\s+type: boolean\s+default: false/);
  assert.match(checks,/if: .*inputs\.prepare_x_drafts.*\s+continue-on-error: true/);
  assert.match(checks,/node scripts\/x-publish\.mjs --prepare > x-drafts\.md/);
  assert.match(checks,/name: \$\{\{ steps\.bundle\.outputs\.name \}\}-x-drafts\s+path: x-drafts\.md/);
  assert.match(workflow,/prepare_x_drafts: .*github\.event_name != 'pull_request'.*default_branch/);
  const after=workflow.split(/uses: actions\/deploy-pages@\S+/)[1];
  assert.ok(after.includes('name: ${{ needs.checks.outputs.site_artifact }}-x-drafts'));
  assert.match(after,/steps\.deployment\.outcome == 'success'.*default_branch/);
  assert.match(after,/cat x-drafts\.md >> "\$GITHUB_STEP_SUMMARY"/);
  assert.doesNotMatch(checks+workflow,/secrets\.X_|X_AUTO_POST|x-publishing|--publish\b/);
});

test('the same build, edits, renames, restored archives and new series are silent',async()=>{
  const index=JSON.parse(await readFile('dist/search-index.json','utf8'));
  assert.deepEqual(additions(index,index,true),[]);
  const edited={...old,title:'改标题'};
  const moved={...previousPaper,url:'/publications/moved/'};
  const archived={...note,archiveOnly:true};
  assert.deepEqual(additions([...initial,archived],[edited,moved,note,{kind:'series'}]),[]);
  assert.deepEqual(additions(initial,[...initial,archived]),[]);
});

test('one editable intent per new article and paper with distinct canonical links',async()=>{
  const rows=additions(initial,[...initial,note,paper,{...note,url:'/blog/alias.html'}]);
  assert.deepEqual(rows,[note,paper]);
  const links=intents(summary(rows));
  assert.equal(links.length,2);
  for (const [i,link] of links.entries()) {
    assert.deepEqual([...link.searchParams.keys()],['text','url']);
    assert.equal(link.searchParams.get('text'),rows[i].title+'\n\n'+rows[i].description);
    assert.equal(link.searchParams.get('url'),site.url+rows[i].url);
  }
});

test('daily math is optional and only the latest new entry is suggested',()=>{
  const newer={...math,date:'2026-12-21',url:'/math/2026-12-21/'};
  const latest={...math,date:'2026-12-22',url:'/math/2026-12-22/'};
  const current=[...initial,note,latest,newer];
  assert.deepEqual(additions(initial,current),[note]);
  assert.deepEqual(additions(initial,current,true),[latest,note]);
  assert.deepEqual(additions(current,current,true),[]);
});

test('the only comparison request is a read of the public site, with no credentials',async()=>{
  let requests=0;
  const request=async(url,options)=>{
    requests++;
    assert.equal(url.origin,site.url);
    assert.equal(url.pathname,'/search-index.json');
    assert.ok(url.searchParams.has('before'));
    assert.equal(options.redirect,'error');
    assert.equal(options.method,undefined);
    assert.equal(options.headers,undefined);
    assert.equal(options.body,undefined);
    return Response.json(initial);
  };
  const result=await prepare([...initial,note],{request});
  assert.equal(requests,1);
  assert.equal(intents(result).length,1);
});

test('missing, unrelated or corrupt indexes never generate a backlog',async()=>{
  for(const bad of [null,{},[],[old],[math],[{...old,url:'//untrusted.test/'},previousPaper],
      [{...old,title:'other',url:'/blog/other.html'},previousPaper]]) {
    const md=await prepare([...initial,note,paper],{request:async()=>Response.json(bad)});
    assert.match(md,/已跳过/);
    assert.equal(intents(md).length,0);
  }
  for(const request of [async()=>new Response('',{status:404}),async()=>{throw Error('unavailable');}])
    assert.match(await prepare(initial,{request}),/已跳过/);
});

test('drafts protect Markdown links, neutralize mentions and fit Chinese text',()=>{
  const md=draft({...note,title:'[公式](1) <tag> @test',description:'https://example.com/ '+'测试😀'.repeat(130)});
  assert.doesNotMatch(md,/\[公式\]\(1\)|<tag>|@test|example\.com/);
  const [link]=intents(md);
  const text=link.searchParams.get('text');
  assert.ok(text.startsWith('[公式](1) <tag> ＠test'));
  assert.ok(text.endsWith('…'));
  assert.ok([...text].reduce((n,c)=>n+(c.codePointAt(0)<128?1:2),0)+24<=280);
  assert.throws(()=>draft({...note,url:'https://elsewhere.example/'}),/Unexpected URL/);
});

test('offline preview is usable without X or GitHub credentials',()=>{
  const result=spawnSync(process.execPath,['scripts/x-publish.mjs','--preview'],{encoding:'utf8',env:{}});
  assert.equal(result.status,0,result.stderr);
  const links=intents(result.stdout);
  assert.equal(links.length,2);
  assert.ok(links.some(link=>link.searchParams.get('url').startsWith(site.url+'/blog/')));
  assert.ok(links.some(link=>link.searchParams.get('url').startsWith(site.url+'/publications/')));
});
