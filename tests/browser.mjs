import {chromiumExecutable} from './browser-options.mjs';
import { chromium } from '@playwright/test';
import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import {serve} from '../scripts/serve.mjs';
const server=serve(4175);
const executablePath=chromiumExecutable();
const visiblePosts=JSON.parse(await fs.readFile('dist/search-index.json','utf8')).filter(p=>p.kind==='article'&&!p.archiveOnly);
const browser=await chromium.launch({...(executablePath?{executablePath}:{}),headless:true,args:['--no-sandbox']});
const page=await browser.newPage({viewport:{width:1440,height:1000}}),errors=[];page.on('pageerror',e=>errors.push(e.message));
try{
 await page.goto('http://localhost:4175/');assert.equal(await page.locator('.recent-notes > a').count(),4);await page.locator('[data-language-choice="en"]').click();assert.equal(await page.locator('.hero-copy h1 [data-lang="zh"]').isVisible(),false);await page.reload();assert.equal(await page.locator('[data-language-choice="en"]').getAttribute('aria-pressed'),'true');assert.equal(await page.locator('select#site-language').count(),0);
 await page.waitForSelector('[data-daily-math][data-rendered="true"]');assert.equal(await page.locator('#surface-toggle').count(),0);
 // Navigation follows scroll direction, but never hides during keyboard, menu, or search use.
 await page.emulateMedia({reducedMotion:'reduce'});
 const header=page.locator('.lab-header');
 const scrollTo=async y=>{
  await page.evaluate(y=>{document.activeElement?.blur();window.scrollTo({top:y,behavior:'instant'});},y);
  await page.evaluate(()=>new Promise(requestAnimationFrame));
 };
 for(const width of [1440,390]){
  await page.setViewportSize({width,height:900});await scrollTo(0);
  const mainTop=await page.locator('#main').evaluate(n=>n.getBoundingClientRect().top+scrollY);
  await scrollTo(500);await page.waitForFunction(()=>document.querySelector('.lab-header').classList.contains('is-retracted'));
  assert.ok((await header.boundingBox()).y+(await header.boundingBox()).height<=0,'navigation leaves the reading area');
  assert.equal(await page.locator('#main').evaluate(n=>n.getBoundingClientRect().top+scrollY),mainTop,'retracting navigation must not shift page content');
  await scrollTo(450);await page.waitForFunction(()=>!document.querySelector('.lab-header').classList.contains('is-retracted'));
  await scrollTo(550);await page.waitForFunction(()=>document.querySelector('.lab-header').classList.contains('is-retracted'));
  await page.keyboard.press('Tab');assert.equal(await header.evaluate(n=>n.classList.contains('is-retracted')),false,'keyboard navigation reveals the header');
  if(width===390){
   await scrollTo(0);await page.locator('.mobile-menu').click();await scrollTo(600);
   assert.equal(await header.evaluate(n=>n.classList.contains('is-retracted')),false,'expanded menu remains visible');
   await page.keyboard.press('Escape');assert.equal(await page.locator('.mobile-menu').getAttribute('aria-expanded'),'false');
   await page.locator('.mobile-menu').click();
   const boxes=await page.locator('.desktop-nav.open a').evaluateAll(nodes=>nodes.map(n=>n.getBoundingClientRect()));
   assert.equal(boxes.length,6);
   assert.equal(new Set(boxes.map(b=>b.y)).size,2);
   assert.ok(boxes.every(b=>b.height>=44));
   await page.mouse.click(12,820);
   const recent=page.locator('.recent-notes > a').first();
   const summary=await recent.locator('p').boundingBox();
   assert.ok(summary.width >= (await recent.boundingBox()).width-1,'recent descriptions span the row on mobile');
   assert.equal(await page.locator('.mobile-menu').getAttribute('aria-expanded'),'false');
  }
  await scrollTo(0);await scrollTo(700);await page.waitForFunction(()=>document.querySelector('.lab-header').classList.contains('is-retracted'));
  await page.keyboard.press('Control+k');await page.waitForSelector('#knowledge-search[open]');
  assert.equal(await header.evaluate(n=>n.classList.contains('is-retracted')),false,'search reveals navigation');
  await page.keyboard.press('Escape');await scrollTo(0);
 }
 await page.setViewportSize({width:1440,height:1000});await page.emulateMedia({reducedMotion:'no-preference'});
 await page.locator('.search-trigger').click();
 // Start from an empty result set so cached/default results cannot satisfy the next query.
 await page.locator('#global-search').fill('no-such-result-1234');
 await page.locator('.search-results .empty-state').waitFor({state:'visible'});
 assert.equal(await page.locator('.search-result').count(),0);
 await page.locator('#global-search').fill('EventProp');
 const spikeResult=page.locator('.search-results a[href="/blog/spike_notes.html"]');
 await spikeResult.waitFor({state:'visible'});
 assert.equal(await spikeResult.count(),1);
 assert.equal(await page.locator('.search-results a[href="/blog/tesla-roadster-2-physics.html"]').count(),0,'search excludes an unrelated article');
 await page.keyboard.press('Escape');assert.equal(await page.locator('dialog').isVisible(),false);
 // Catalog membership grows with publication; compare article identities, not fixed totals.
 const visibleLibraryUrls=()=>page.locator('[data-library] .knowledge-card:visible .card-link').evaluateAll(links=>links.map(link=>link.getAttribute('href')).sort());
 const categoryUrls=category=>visiblePosts.filter(post=>category==='all'||post.category===category).map(post=>post.url).sort();
 await page.goto('http://localhost:4175/blog/?category=physics');
 assert.deepEqual(await visibleLibraryUrls(),categoryUrls('physics'),'category deep link shows every physics article and no unrelated articles');
 await page.locator('[data-view="list"]').click();
 assert.equal(await page.locator('[data-library]').getAttribute('data-layout'),'list');
 await page.reload();
 assert.equal(await page.locator('[data-view="list"]').getAttribute('aria-pressed'),'true');
 assert.deepEqual(await visibleLibraryUrls(),categoryUrls('physics'));
 await page.locator('[data-view="gallery"]').click();
 assert.equal(await page.locator('[data-view="gallery"]').getAttribute('aria-pressed'),'true');
 const categories=await page.locator('[data-category-filter]').evaluateAll(buttons=>buttons.map(button=>button.dataset.categoryFilter));
 for(const category of categories){
  await page.locator(`[data-category-filter="${category}"]`).click();
  assert.deepEqual(await visibleLibraryUrls(),categoryUrls(category),`${category}: visible articles match the published catalog`);
 }
 await page.locator('[data-category-filter="all"]').click();
 await page.locator('#library-search').fill('CUDA Rust');
 const searchUrls=await visibleLibraryUrls();
 assert.ok(searchUrls.includes('/blog/cuda-rust-two-tracks-blog.html'),'multi-word search finds the CUDA/Rust article');
 assert.ok(!searchUrls.includes('/blog/waves-and-phase.html'),'multi-word search hides an unrelated article');
 await page.locator('#library-search').fill('no-such-result-1234');
 assert.deepEqual(await visibleLibraryUrls(),[]);
 assert.equal(await page.locator('.empty-state').isVisible(),true);
 await page.locator('[data-reset-filters]').click();
 assert.deepEqual(await visibleLibraryUrls(),categoryUrls('all'),'reset restores the complete published catalog');
 await page.goto('http://localhost:4175/blog/spike_notes.html');assert.equal(await page.locator('.paired-article').count(),1);assert.equal(await page.locator('.article-toc nav a').count(),8);assert.ok(await page.locator('.parallel-text').count()>=170,'full bilingual article remains present');
 const first=page.locator('.chapter-lead.parallel-text').first();assert.equal(await first.locator('[data-lang="en"]').isVisible(),true);assert.equal(await first.locator('[data-lang="zh"]').isVisible(),false);
 await page.locator('[data-language-choice="both"]').click();assert.equal(await first.locator('[data-lang="zh"]').isVisible(),true);const englishBox=await first.locator('.parallel-en').boundingBox(),chineseBox=await first.locator('.parallel-zh').boundingBox();assert.ok(chineseBox.y>=englishBox.y+englishBox.height);
 await page.locator('#lab-lif > .reading-explore > summary').click();
 const before=await page.locator('#lif-detail').innerText();await page.locator('#lif-input').fill('0.5');await page.locator('#lif-input').dispatchEvent('input');assert.notEqual(await page.locator('#lif-detail').innerText(),before);assert.ok((await page.locator('#lif-detail').innerText()).includes('no threshold crossing'));
 await page.locator('[data-language-choice="zh"]').click();assert.equal(await first.locator('[data-lang="en"]').isVisible(),false);assert.equal(await first.locator('[data-lang="zh"]').isVisible(),true);assert.ok(await page.evaluate(()=>Boolean(window.SpikeNotes)));
 await page.goto('http://localhost:4175/publications/');
 await page.locator('.pub-pin[data-region="slam"]').focus();
 assert.ok(await page.locator('[data-preview="slam"]').isVisible());
 await page.keyboard.press('Enter');
 await page.waitForSelector('#slam[aria-current]');
 await page.locator('.pub-query input').fill('CaRtGS');
 assert.equal(await page.locator('.pub-row:visible').count(),1);
 await page.locator('#cartgs h3 a').click();
 await page.locator('.pub-marker[data-step="2"]').click();
 assert.equal(await page.locator('[data-layer].is-active').getAttribute('data-layer'),'2');
 await page.keyboard.press('Escape');
 assert.equal(await page.locator('[data-layer].is-active').count(),0);
 const updates=page.locator('.pub-budget tbody [data-updates]');
 assert.deepEqual(await updates.allTextContents(),['1','1','1','2']);
 await page.locator('#door-loss').evaluate(node=>{
  node.value='0.12';node.dispatchEvent(new Event('input',{bubbles:true}));
 });
 assert.deepEqual(await updates.allTextContents(),['1','1','2','1']);
 await page.goto('http://localhost:4175/blog/parallel-libraries-dense-sparse.html#schedule-comparison');
 await page.locator('.pb-switches button[value="dense"]').click();
 await page.locator('.pb-switches button[value="peak_tree_pss_mib"]').click();
 assert.match(await page.locator('#schedule-comparison tbody tr').first().textContent(),/32\.9[\s\S]*129\.0/);
 await page.goto('http://localhost:4175/blog/rust-vs-cpp-blog.html');await page.locator('#step-next').click();await page.locator('[data-code-mode="fixed"]').first().click();assert.equal(errors.length,0,errors.join('\n'));
 await page.goto('http://localhost:4175/blog/benchmark-with-evidence.html');await page.locator('[data-language-choice="en"]').click();const lab=page.locator('[data-benchmark-lab]');await lab.locator('[data-benchmark-run]').click();await page.waitForFunction(()=>document.querySelector('[data-benchmark-lab] [data-benchmark-result]').textContent.includes('Verified'));assert.equal(await lab.locator('[data-benchmark-export]').isEnabled(),true);
 const downloadPromise=page.waitForEvent('download');await lab.locator('[data-benchmark-export]').click();const download=await downloadPromise;const data=JSON.parse(await fs.readFile(await download.path(),'utf8'));assert.equal(data.samples.plain.length,15);assert.equal(data.samples.unrolled.length,15);assert.ok(data.expected>0);
 // A single experiment survives all language changes without duplicated controls.
 const numbers=text=>text.replace('×4','').match(/\d+(?:\.\d+)?/g);
 const englishResult=await lab.locator('[data-benchmark-result]').innerText();
 await page.locator('[data-language-choice="zh"]').click();
 const chineseLab=page.locator('[data-benchmark-lab]');
 assert.equal(await chineseLab.count(),1);
 assert.equal(await chineseLab.locator('[data-benchmark-run]').count(),1);
 assert.deepEqual(numbers(await chineseLab.locator('[data-benchmark-result]').innerText()),numbers(englishResult));
 assert.equal(await chineseLab.locator('[data-benchmark-export]').isEnabled(),true);
 await page.locator('[data-language-choice="both"]').click();
 assert.equal(await page.locator('[data-benchmark-lab]:visible').count(),1);
 assert.equal(await chineseLab.locator('.benchmark-row').count(),6);
 assert.match(await chineseLab.locator('[data-benchmark-result]').innerText(),/Verified/);
 assert.match(await chineseLab.locator('[data-benchmark-result]').innerText(),/校验通过/);
 await chineseLab.locator('[data-benchmark-size]').selectOption('65536');
 assert.equal(await chineseLab.locator('[data-benchmark-export]').isEnabled(),false);
 assert.match(await chineseLab.locator('[data-benchmark-result]').innerText(),/Not run yet/);
 await page.goto('http://localhost:4175/blog/waves-and-phase.html');
 await page.locator('[data-wave-lab] > .reading-explore > summary').click();
 await page.locator('[data-language-choice="en"]').click();
 await page.locator('[data-wave-phase]').fill('2.5');
 await page.locator('[data-wave-k]').fill('2.1');
 await page.locator('[data-wave-pause]').click();
 const paused=await page.locator('[data-wave-pause]').getAttribute('aria-pressed');
 await page.locator('[data-language-choice="zh"]').click();
 assert.equal(await page.locator('[data-wave-phase]').inputValue(),'2.5');
 assert.equal(await page.locator('[data-wave-pause]').getAttribute('aria-pressed'),paused);
 assert.equal(await page.locator('[data-wave-k]').inputValue(),'2.1');
 await page.locator('[data-language-choice="both"]').click();
 assert.equal(await page.locator('[data-wave-lab]:visible').count(),1);
 assert.equal(await page.locator('[data-wave-lab] canvas').count(),1);
 assert.equal(await page.locator('[data-wave-phase]').inputValue(),'2.5');
 assert.equal(await page.locator('[data-wave-pause]').getAttribute('aria-pressed'),paused);
 assert.equal(await page.locator('[data-wave-pause] [data-lang="en"]').isVisible(),true);
 assert.equal(await page.locator('[data-wave-pause] [data-lang="zh"]').isVisible(),true);
 await page.goto('http://localhost:4175/blog/rust-vs-cpp-blog.html');
 await page.locator('[data-language-choice="en"]').click();
 for(const key of ['unreal','qt','cuda','embedded','legacy']){
  await page.locator(`[data-scenario="${key}"]`).click();
  await page.waitForFunction(()=>document.querySelector('#scenario-result [data-lang="en"]'));
  assert.doesNotMatch(await page.locator('#scenario-result').innerText(),/[\u3400-\u9fff]/);
 }
 await page.locator('[data-code-mode="fixed"]').click();
 await page.waitForFunction(()=>document.querySelector('#rust-result [data-lang="en"]'));
 assert.match(await page.locator('#rust-result').innerText(),/independent integer/);
 await page.setViewportSize({width:390,height:844});
 for(const url of ['/','/blog/','/categories/','/archive/','/about/','/blog/spike_notes.html','/blog/rust-vs-cpp-blog.html','/blog/cuda-rust-two-tracks-blog.html','/blog/waves-and-phase.html','/blog/benchmark-with-evidence.html']){
  await page.goto('http://localhost:4175'+url);for(const mode of ['both','en','zh']){await page.locator(`[data-language-choice="${mode}"]`).click();await page.evaluate(()=>new Promise(requestAnimationFrame));assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),`${url} overflow in ${mode}`);}
 }
 assert.equal(errors.length,0,errors.join('\n'));console.log('Browser checks passed: bilingual persistence, search, filters, experiments, export, mobile layout, no script errors.');
}finally{await browser.close();server.close();}
