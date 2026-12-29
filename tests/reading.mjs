import {chromium} from '@playwright/test';
import assert from 'node:assert/strict';
import {serve} from '../scripts/serve.mjs';
import {chromiumExecutable} from './browser-options.mjs';
const server=serve(4195),browser=await chromium.launch({executablePath:chromiumExecutable(),headless:true,args:['--no-sandbox']});
try{
 const page=await browser.newPage();await page.addInitScript(()=>localStorage.setItem('feng-language','en'));
 await page.goto('http://localhost:4195/blog/?ref=reading&sort=unknown#main');
 const sort=page.locator('#article-sort');
 assert.equal(await sort.inputValue(),'newest');
 await sort.selectOption('title');
 assert.equal(new URL(page.url()).searchParams.get('sort'),'title');
 for(const mode of ['en','zh','both','en']){
  await page.locator(`[data-language-choice=${mode}]`).click();
  const lang=mode==='zh'?'zh':'en';
  const titles=await page.locator(`[data-library] .knowledge-card h3 [data-lang=${lang}]`).allTextContents();
  const collator=new Intl.Collator(lang==='zh'?'zh-CN':'en',{numeric:true,sensitivity:'base'});
  assert.deepEqual(titles,[...titles].sort(collator.compare),`${mode}: alphabetical order must match the visible language`);
 }
 await page.locator('[data-category-filter=systems]').click();
 await page.locator('[data-language-choice=zh]').click();
 assert.equal(await page.locator('[data-category-filter=systems]').getAttribute('aria-pressed'),'true');
 await sort.selectOption('oldest');await page.locator('[data-language-choice=en]').click();
 const cards=page.locator('[data-library] .knowledge-card:visible');
 const visibleDates=()=>cards.evaluateAll(nodes=>nodes.map(n=>n.dataset.date));
 const dates=await visibleDates();
 assert.deepEqual(dates,[...dates].sort(),'language changes preserve date sorting');
 const filtered=new URL(page.url());
 assert.equal(filtered.searchParams.get('category'),'systems');
 assert.equal(filtered.searchParams.get('sort'),'oldest');
 assert.equal(filtered.searchParams.get('ref'),'reading');
 assert.equal(filtered.hash,'#main');
 const first=cards.first().locator('.card-link');
 const firstUrl=new URL(await first.getAttribute('href'),filtered);
 await first.press('Enter');
 await page.waitForURL(firstUrl.href);
 await page.goBack();
 assert.equal(page.url(),filtered.href);
 assert.equal(await sort.inputValue(),'oldest');
 assert.deepEqual(await visibleDates(),dates,'Back restores the order of the cards as well as the selector');
 await page.locator('#library-search').fill('CUDA');
 await sort.selectOption('title');
 await page.reload();
 assert.equal(await page.locator('#library-search').inputValue(),'CUDA');
 assert.equal(await sort.inputValue(),'title');
 await sort.selectOption('newest');
 assert.equal(new URL(page.url()).searchParams.has('sort'),false);
 await page.goto('http://localhost:4195/categories/');
 for(const mode of ['en','zh','both']){
  await page.locator(`[data-language-choice=${mode}]`).click();
  const headings=await page.locator('.category-group h2').allInnerTexts();
  if(mode==='en')assert.ok(headings.every(t=>!/[\u4e00-\u9fff]/.test(t)));
  if(mode==='zh')assert.ok(headings.every(t=>!/[A-Za-z]/.test(t)));
  if(mode==='both')assert.ok(headings.every(t=>/[A-Za-z]/.test(t)&&/[\u4e00-\u9fff]/.test(t)));
 }
 await page.locator('.search-trigger').click();await page.locator('#global-search').fill('cuTile');
 const searchResult=page.locator('.search-result[href="/blog/cuda-rust-two-tracks-blog.html"]');
 await searchResult.waitFor({state:'visible'});
 for(const mode of ['en','zh','both']){
  await page.evaluate(mode=>document.querySelector(`[data-language-choice=${mode}]`).click(),mode);
  const text=await searchResult.locator('small').innerText();
  assert.equal(text.includes('SYSTEMS'),mode!=='zh');assert.equal(text.includes('系统与性能'),mode!=='en');
 }
 const article='http://localhost:4195/blog/optimizers-01-gradient-and-momentum.html';
 await page.goto(article);
 const term=page.locator('.trace-term[data-trace="step53"]:visible').first();
 const sample=page.locator('tr[data-trace="step53"]');
 const step=page.locator('.loss-study input');
 const hover=async node=>{
  await node.evaluate(n=>n.scrollIntoView({block:'center',behavior:'instant'}));
  await node.hover();
 };
 await hover(term);
 assert.equal(await sample.evaluate(n=>n.classList.contains('trace-lit')),true);
 assert.equal(await step.inputValue(),'53');
 await page.mouse.move(1,1);
 assert.equal(await page.locator('.trace-lit').count(),0);
 await hover(sample.locator('td').first());
 assert.equal(await term.evaluate(n=>n.classList.contains('trace-lit')),true);
 assert.equal(await page.locator('.trace-column').innerText(),'GD');
 await page.mouse.move(1,1);
 await term.focus();
 assert.equal(await page.locator('tr.trace-lit').count(),1);
 await page.keyboard.press('Escape');
 assert.equal(await page.locator('.trace-lit').count(),0);
 await step.focus();
 await page.keyboard.press('ArrowLeft');
 assert.equal(await page.locator('.loss-study output').innerText(),'t = 52');
 const heavy=page.locator('.loss-lines button').nth(1);
 await hover(heavy);
 assert.equal(await page.locator('.run-quiet').count(),2);
 await page.mouse.move(1,1);
 assert.equal(await page.locator('.run-quiet').count(),0);

 const position=page.locator('.valley-projection output span').last();
 assert.equal(await position.innerText(),'y₂ = 4');
 await hover(page.locator('.trace-term[data-trace="damped"]:visible').first());
 assert.equal(await position.innerText(),'y₂ = 0.64');
 await page.mouse.move(1,1);
 assert.equal(await position.innerText(),'y₂ = 4');
 await page.locator('[data-rate="0.01"]').click();
 await page.mouse.move(1,1);
 assert.equal(await position.innerText(),'y₂ = 0');

 const mobile=await browser.newPage({hasTouch:true,viewport:{width:320,height:700},locale:'zh-CN'});
 await mobile.goto(article);
 await mobile.locator('button[data-rate="0.02"]').tap();
 assert.equal(await mobile.locator('.valley-projection output span').last().innerText(),'y₂ = 1');
 await mobile.locator('.trace-term[data-trace="slope"]:visible').first().tap();
 assert.equal(await mobile.locator('div[data-trace="slope"].trace-lit').count(),1);
 await mobile.evaluate(()=>document.querySelector('[data-language-choice=both]').click());
 assert.equal(await mobile.locator('.trace-lit').count(),0);
 await mobile.evaluate(()=>document.fonts.ready);
 assert.ok(await mobile.locator('.valley-study,.loss-study,.loss-lines button').evaluateAll(
  nodes=>nodes.every(n=>n.scrollWidth<=n.clientWidth+1)));
 const note=slug=>'http://localhost:4195/blog/'+slug+'.html';
 await mobile.goto(note('jiuzhaigou-water-and-mountains'));
 const dockTop=async()=>mobile.locator('.article-action-dock').evaluate(n=>n.getBoundingClientRect().top);
 await mobile.evaluate(()=>scrollTo({top:800,behavior:'instant'}));
 await mobile.waitForFunction(()=>document.querySelector('.article-action-dock').getBoundingClientRect().top>=innerHeight);
 await mobile.evaluate(()=>scrollBy({top:-90,behavior:'instant'}));
 await mobile.waitForFunction(()=>document.querySelector('.article-action-dock').getBoundingClientRect().bottom<=innerHeight);
 assert.ok(await dockTop()<700);
 const zoom=mobile.locator('.photo-focus').first();
 assert.equal(await zoom.getAttribute('aria-label'),'Inspect photo detail / 查看照片细节');
 await zoom.tap();
 assert.equal(await zoom.getAttribute('aria-pressed'),'true');
 await zoom.tap();
 assert.equal(await zoom.getAttribute('aria-pressed'),'false');
 await mobile.locator('[data-language-choice=zh]').evaluate(el=>el.click());
 assert.equal(await zoom.getAttribute('aria-label'),'查看照片细节');
 await mobile.goto(note('human-visual-system'));
 const touchCursor=mobile.locator('#vision-cell .response-time');
 await mobile.locator('#vision-cell .v-trace svg').last().tap({position:{x:24,y:16}});
 assert.equal(await touchCursor.getAttribute('aria-valuetext'),'增亮前');
 const selectedTime=await touchCursor.inputValue();
 await mobile.locator('[data-language-choice=both]').evaluate(el=>el.click());
 assert.equal(await touchCursor.inputValue(),selectedTime);
 assert.equal(await touchCursor.getAttribute('aria-valuetext'),'Before the light increase / 增亮前');
 await mobile.goto(note('human-memory-systems'));
 assert.ok(await mobile.locator('.article-toc details:not([open])').count());
 assert.equal(await mobile.locator('.recall-cue details').isVisible(),false);
 await mobile.locator('.recall-cue > summary').tap();
 await mobile.locator('.recall-cue details summary').tap();
 assert.ok(await mobile.locator('.recall-cue details p').isVisible());
 await mobile.close();
 await page.goto(note('human-visual-system'));
 const cursor=page.locator('#vision-cell .response-time');
 const slider=await cursor.boundingBox(),plot=await page.locator('#vision-cell .v-trace svg').last().boundingBox();
 assert.ok(Math.abs(slider.x+slider.width/2-plot.x-plot.width/2)<1,'slider follows the time axis');
 assert.equal(await cursor.getAttribute('aria-valuetext'),'Bright interval');
 await cursor.press('End');
 assert.equal(await cursor.getAttribute('aria-valuetext'),'After the light increase');
 assert.deepEqual(await page.locator('#vision-cell svg line').evaluateAll(lines=>lines.map(l=>l.getAttribute('x1'))),Array(4).fill('470'));

 // One different input must actually distinguish the two simulated circuits.
 await page.goto(note('learning-chip'));
 const pair=page.locator('#write-pair');
 assert.equal(await pair.locator('output').textContent(),'A = 127 · B = 127');
 await pair.locator('input').press('Space');
 assert.equal(await pair.locator('output').textContent(),'A = 127 · B = 126');
 assert.equal(await pair.locator('[data-weight=b]').textContent(),'126');
 await pair.locator('input').uncheck();
 assert.equal(await pair.locator('[data-weight=initial]').textContent(),'126');

 // Replay the two histories directly, independently of the graph’s closed form.
 await page.goto(note('optimizers-02-adaptive-steps'));
 const steps=page.locator('#spike-age');
 await steps.press('Home');
 const sums=[0,0],means=[0,0];
 for(let n=1;n<=110;n++){
   const squares=[1,n===10?100:1];
   for(let j=0;j<2;j++){
     sums[j]+=squares[j];
     means[j]=.9*means[j]+.1*squares[j];
   }
   if(n<=10)continue;
   if(n>11)await steps.press('ArrowRight');
   if([11,13,30,60,110].includes(n)){
     const expected=[sums,means].map(([base,spiked])=>(100*Math.sqrt(base/spiked)).toFixed(1)+'%');
     assert.deepEqual(await page.locator('#spike-history output b').allTextContents(),expected);
   }
 }
 await page.goto(note('smart-money-concepts'));
 const endings=page.locator('.smc-endings');
 assert.ok(await endings.isVisible());
 await page.locator('.smc-cut input').check();
 assert.ok(await endings.isHidden());
 await page.locator('.smc-cut input').press('Space');
 assert.ok(await endings.isVisible());

 const plain=await browser.newPage({javaScriptEnabled:false});
 await plain.goto(article);
 assert.equal(await plain.locator('.loss-study').isVisible(),false);
 assert.ok(await plain.locator('.loss-static img').first().isVisible());
 assert.ok(await plain.locator('tr[data-trace="step53"]').isVisible());
 await plain.goto(note('learning-chip'));
 assert.ok(await plain.locator('#write-pair svg').isVisible());
 assert.ok(await plain.locator('#write-pair label').isHidden());
 await plain.goto(note('optimizers-02-adaptive-steps'));
 assert.ok(await plain.locator('#spike-history figcaption').isVisible());
 assert.ok(await plain.locator('#spike-age').isHidden());
 await plain.close();
 console.log('Reading checks passed for navigation, languages, paired evidence, optimizer charts, mobile tools, photo details, recall and vision traces.');
}finally{await browser.close();server.close();}
