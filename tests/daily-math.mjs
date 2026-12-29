import {chromium,expect} from '@playwright/test';
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {serve} from '../scripts/serve.mjs';
import {chromiumExecutable} from './browser-options.mjs';
import {addDays,dateInfo,dailySceneAt} from '../src/scripts/daily-math.js';
import {loadDailyMath} from '../scripts/daily-math.mjs';
import {mathArchive} from '../scripts/daily-math-views.mjs';
const {entries:scenes}=await loadDailyMath();
const server=serve(4236),browser=await chromium.launch({executablePath:chromiumExecutable(),headless:true,args:['--no-sandbox']});
const require=createRequire(import.meta.url),errors=[];
try{
 const page=await browser.newPage({viewport:{width:1440,height:1000},reducedMotion:'reduce'});
 page.on('pageerror',e=>errors.push(e.message));
 await page.addInitScript(()=>{
  localStorage.setItem('feng-language','both');
  localStorage.setItem('feng-math-motion','static'); // Legacy settings must not stop either animation.
  window.dailyMathDraws=0;
  const clearRect=CanvasRenderingContext2D.prototype.clearRect;
  CanvasRenderingContext2D.prototype.clearRect=function(...args){
   if(this.canvas.id==='surface-canvas')window.dailyMathDraws++;
   return clearRect.apply(this,args);
  };
 });
 const start=Date.parse('2026-10-06T08:00:00Z');
 await page.clock.install({time:new Date(start)});
 // Freeze before navigation so a slow CI page load cannot overtake the pause time.
 await page.clock.pauseAt(new Date(start+3600000));
 const root=page.locator('[data-daily-math]');
 const currentCopy=page.locator('[data-math-copy]:not([hidden])');
 const dateLink=root.locator('a:has(time[data-math-date])');
 await page.goto('http://localhost:4236/');
 await expect(root).toHaveAttribute('data-scene','fourier');
 await expect(root).toHaveAttribute('data-rendered','true');
 await page.evaluate(()=>document.fonts.ready);
 await page.clock.runFor(32);
 assert.equal(await page.locator('.home-hero .daily-math-note').count(),0,'mathematics is separate from the foreground introduction');
 assert.equal(await page.locator('.daily-math-background > canvas').count(),1);
 assert.equal(await page.locator('.daily-math-background > .daily-math-note').count(),1,'animation and explanation belong to the same background layer');
 assert.equal(await root.locator('button,input,.math-aperture').count(),0,'the background has no playback control');
 assert.equal(await page.locator('[data-math-appearance],[data-math-motion]').count(),0,'mathematics has no appearance settings');
 assert.equal(await root.locator('.daily-math-kicker [data-lang="zh"]').textContent(),'背后的数学');
 const canvas=async()=>createHash('sha256').update(await page.locator('#surface-canvas').evaluate(c=>c.toDataURL())).digest('hex');
 const draws=()=>page.evaluate(()=>window.dailyMathDraws);
 async function setReducedMotion(reducedMotion){
  // emulateMedia updates the query before Chromium delivers its change event.
  // Wait on the real browser event before advancing the paused animation clock.
  await page.evaluate(()=>{
   window.dailyMathMotionChanged=false;
   matchMedia('(prefers-reduced-motion: reduce)').addEventListener('change',()=>{window.dailyMathMotionChanged=true;},{once:true});
  });
  await page.emulateMedia({reducedMotion});
  await expect.poll(()=>page.evaluate(()=>window.dailyMathMotionChanged),{
   timeout:5000,message:`Chromium must deliver the ${reducedMotion} media change before checking animation`,
  }).toBe(true);
 }
 // Await native intersection delivery before advancing the paused animation clock.
 async function scrollSceneIntoView(visible){
  await page.evaluate(visible=>{
   window.dailyMathIntersectionObserved=false;
   const observer=new IntersectionObserver(([entry])=>{
    if(entry.isIntersecting===visible){observer.disconnect();window.dailyMathIntersectionObserved=true;}
   });
   observer.observe(document.querySelector('.home-math-stage,.math-diagram'));
   scrollTo({top:visible?0:document.documentElement.scrollHeight,behavior:'instant'});
  },visible);
  await expect.poll(()=>page.evaluate(()=>window.dailyMathIntersectionObserved)).toBe(true);
  await page.clock.runFor(32);
 }
 async function checkIdle(reason){
  const current=await canvas(),count=await draws();
  await page.clock.runFor(800);
  assert.equal(await canvas(),current,reason+' holds the frame');
  assert.equal(await draws(),count,reason+' stops redraws');
  return current;
 }
 async function checkPlayback(){
  await scrollSceneIntoView(true);
  const initial=await canvas(),initialDraws=await draws();await page.clock.runFor(1000);
  assert.notEqual(await canvas(),initial,'visible mathematics animates despite reduced motion and a legacy static setting');
  assert.ok(await draws()-initialDraws<=30,'animation draws at most 30 frames per second');
  for(const preference of ['no-preference','reduce']){
   await setReducedMotion(preference);
   const before=await canvas();await page.clock.runFor(800);
   assert.notEqual(await canvas(),before,'changing the system motion preference keeps mathematics animated');
  }
  await scrollSceneIntoView(false);
  const offscreen=await checkIdle('Leaving the viewport');
  await scrollSceneIntoView(true);await page.clock.runFor(800);
  assert.notEqual(await canvas(),offscreen,'mathematics resumes when it returns to the viewport');
  // Headless Chromium keeps tabs visible; dispatch the document lifecycle explicitly.
  await page.evaluate(()=>{Object.defineProperty(document,'hidden',{configurable:true,value:true});document.dispatchEvent(new Event('visibilitychange'));});
  const hidden=await checkIdle('Hiding the document');
  await page.evaluate(()=>{delete document.hidden;document.dispatchEvent(new Event('visibilitychange'));});
  await page.clock.runFor(800);assert.notEqual(await canvas(),hidden,'mathematics resumes when the document is visible again');
 }
 await checkPlayback();
 await dateLink.click();
 await page.waitForSelector('[data-math-fixed-date="2026-10-06"][data-rendered="true"]');
 await page.clock.runFor(32);
 const scrub=page.locator('.math-controls input'),toggle=page.locator('[data-math-toggle]');
 assert.ok(await page.locator('.math-diagram img').isHidden(),'the dated page replaces its static preview');
 const startFrame=await canvas();
 await scrub.press('ArrowRight');
 assert.notEqual(await canvas(),startFrame,'keyboard seeks to a new phase');
 await expect(toggle.locator('[data-play]')).toBeVisible();
 await checkIdle('Seeking');
 await scrub.press('Home');
 await toggle.click();
 await expect(toggle.locator('[data-pause]')).toBeVisible();
 // Give the short dated entry room to scroll entirely out of view.
 await page.addStyleTag({content:'body {padding-bottom:120vh}'});
 await checkPlayback();
 await toggle.click();
 const paused=await checkIdle('Pausing playback');
 await scrollSceneIntoView(false);
 await scrollSceneIntoView(true);
 assert.equal(await checkIdle('Returning to a paused diagram'),paused,'a manually paused diagram stays paused');
 async function checkTopic(scene){
  assert.equal(await root.getAttribute('data-scene'),scene.id);assert.equal(await root.getAttribute('data-date'),scene.date);
  assert.equal(await page.locator('[data-math-source]').getAttribute('href'),scene.source.url);
  assert.deepEqual(await page.locator('[data-math-related] a').evaluateAll(links=>links.map(link=>link.getAttribute('href'))),(scene.related||[]).map(link=>link.url),'the topic carries its matching internal reading links');
  assert.equal(await root.locator('[data-math-title] [data-lang=en]').textContent(),scene.en);
  assert.equal(await root.locator('[data-math-title] [data-lang=zh]').textContent(),scene.zh);
  assert.equal(await currentCopy.count(),1,'only one topic explanation is visible');
  assert.equal(await currentCopy.getAttribute('data-math-copy'),scene.id);
  for(const [attribute,key] of [['data-math-description','description'],['data-math-reading','reading']]){
   for(const lang of ['en','zh']){
    const paragraph=root.locator(`[${attribute}] [data-lang=${lang}]`);
    const source=scene[key+(lang==='en'?'En':'Zh')];
    assert.equal(await paragraph.evaluate(node=>{
     const clone=node.cloneNode(true);
     clone.querySelectorAll('mjx-container').forEach(math=>math.replaceWith(document.createTextNode(`\\(${math.getAttribute('aria-label')}\\)`)));
     return clone.textContent;
    }),source,'daily changes preserve both the explanation and inline mathematics');
    assert.equal(await paragraph.locator('mjx-container[display]').count(),0,'prose uses inline typesetting');
   }
  }
  const expression=page.locator('[data-math-expression]:visible');
  assert.equal(await expression.count(),1,'only the current topic has a visible equation');
  assert.equal(await expression.getAttribute('data-math-expression'),scene.id);
  assert.equal(await expression.getAttribute('data-latex'),scene.formula);
  const displayed=page.viewportSize().width<=480&&scene.compactFormula?scene.compactFormula:scene.formula;
  assert.equal(await expression.locator('mjx-container[display="true"]:visible').getAttribute('aria-label'),displayed);
 }
 async function checkNarrowMath(scene){
  const formula=page.locator('[data-math-formula]');
  assert.ok(await formula.evaluate(node=>{
   const images=[...node.querySelectorAll('mjx-container > svg')].filter(image=>image.getBoundingClientRect().width>0);
   if(images.length!==1)return false;
   const box=images[0].getBoundingClientRect(),container=node.getBoundingClientRect();
   return box.left>=container.left-1&&box.right<=container.right+1;
  }),`${scene.id}: the complete display equation fits a narrow screen`);
  assert.ok(await root.evaluate(node=>[...node.querySelectorAll('mjx-container:not([display])')].every(math=>{
   const rect=math.getBoundingClientRect(),bounds=math.closest("p,figcaption").getBoundingClientRect(),image=math.querySelector('svg');
   return getComputedStyle(image).display==='inline-block'&&rect.left>=bounds.left-1&&rect.right<=bounds.right+1;
  })),`${scene.id}: inline formulas stay in the text flow without overflowing`);
 }
 const renders=new Set();
 await fs.mkdir('test-results/daily-math',{recursive:true});
 for(let i=0;i<scenes.length;i++){
  const timestamp=Date.parse(scenes[i].date+'T08:00:00Z'),{scene,date}=dailySceneAt(timestamp,scenes);
  await page.goto(`http://localhost:4236/math/${date}/`);
  await page.waitForSelector('[data-math-fixed-date][data-rendered="true"]');
  await page.clock.runFor(32);
  await checkTopic(scene);
  renders.add(await canvas());
  await root.screenshot({path:`test-results/daily-math/${scene.id}.png`});
  await page.setViewportSize({width:320,height:568});await page.clock.runFor(32);
  await checkNarrowMath(scene);
  await page.locator('[data-math-formula]').screenshot({path:`test-results/daily-math/formula-${scene.id}-320.png`});
  await currentCopy.screenshot({path:`test-results/daily-math/inline-${scene.id}-320.png`});
  await page.setViewportSize({width:1440,height:1000});await page.clock.runFor(32);
 }
 assert.equal(renders.size,scenes.length,'each day must render a different construction');
 await page.setViewportSize({width:320,height:568});
 await page.goto('http://localhost:4236/');
 for(const scene of scenes){
  const {date,id}=scene;
  await page.clock.setSystemTime(new Date(date+'T04:00:00Z'));await page.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
  await page.waitForFunction(id=>document.querySelector('[data-daily-math]').dataset.scene===id,id);
  await checkTopic(scene);
  await checkNarrowMath(scene);
  assert.equal(await dateLink.getAttribute('href'),`/math/${date}/`);
  assert.equal(await root.locator(`.daily-math-links a[href="/math/${date}/"]`).count(),1,'the permalink follows the selected day');
  assert.ok(await root.locator('.daily-math-links a[href="/math/"]').isVisible());
 }
 await page.setViewportSize({width:1440,height:1000});
 const boundary=Date.parse('2026-10-13T16:00:00Z');
 await page.clock.setSystemTime(new Date(boundary-1000));await page.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 await expect(root).toHaveAttribute('data-scene','euler');
 const yesterday=await canvas();
 await page.clock.runFor(1100);
 await expect(root).toHaveAttribute('data-scene','taylor');
 await checkTopic(dailySceneAt(boundary,scenes).scene);
 assert.equal(await dateLink.getAttribute('href'),'/math/2026-10-14/','the date link updates at midnight');
 assert.notEqual(await canvas(),yesterday,'the background updates at midnight');
 // Check actual screen shapes, including short landscape and high-DPI/4K displays.
 assert.equal(await page.locator('.daily-math-space').count(),0,'background must not reserve an illustration panel');
 for(const [width,height] of [[3840,2160],[2560,1440],[1920,1080],[1440,900],[1366,768],[1024,768],[960,720],[768,1024],[390,844],[320,568],[844,390]]){
  await page.setViewportSize({width,height});
  for(const mode of ['en','zh','both']){
   await page.evaluate(()=>window.scrollTo({top:0,behavior:'instant'}));await page.clock.runFor(32);
   await page.locator(`[data-language-choice="${mode}"]`).click();await page.clock.runFor(32);
   await page.evaluate(()=>document.fonts.ready);
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),`${width}×${height} ${mode}: page overflow`);
   const title=page.locator('[data-math-title]');
   assert.equal(await title.locator('[data-lang="en"]').isVisible(),mode!=='zh');
   assert.equal(await title.locator('[data-lang="zh"]').isVisible(),mode!=='en');
   assert.equal(await currentCopy.locator('[data-math-description] [data-lang=en]').isVisible(),mode!=='zh');
   assert.equal(await currentCopy.locator('[data-math-description] [data-lang=zh]').isVisible(),mode!=='en');
   assert.equal(await currentCopy.locator('[data-math-reading] [data-lang=en]').isVisible(),mode!=='zh');
   assert.equal(await currentCopy.locator('[data-math-reading] [data-lang=zh]').isVisible(),mode!=='en');
   if(width<=960){
    const mathBox=await page.locator('.daily-math-note').boundingBox(),profileBox=await page.locator('.hero-profile').boundingBox();
    assert.ok(mathBox.y+mathBox.height<=profileBox.y+1,'narrow screens prioritize the mathematical explanation before the author profile');
    const links=await page.locator('.daily-math-links').boundingBox(),intro=await page.locator('.hero-profile .hero-description').boundingBox();
    assert.ok(links.y+links.height+24<=intro.y,'leave readable spacing between the annotations and the profile');
    const principle=await currentCopy.locator('[data-math-description]').boundingBox();
    if(height>=720)assert.ok(principle.y<height-60,'the principle starts within the opening screen');
   }
   const geometry=await page.evaluate(()=>{
    const stage=document.querySelector('[data-daily-math]'),canvas=stage.querySelector('canvas');
    const rect=node=>{const r=node.getBoundingClientRect();return {x:r.x,y:r.y,width:r.width,height:r.height,bottom:r.bottom,right:r.right};};
    return {stage:rect(stage),canvas:rect(canvas),note:rect(stage.querySelector('.daily-math-note')),position:getComputedStyle(canvas).position,pointerEvents:getComputedStyle(canvas).pointerEvents,pixels:canvas.width*canvas.height};
   });
   assert.deepEqual(geometry.canvas,geometry.stage,`${width}×${height} ${mode}: canvas must fill the complete hero`);
   assert.equal(geometry.position,'absolute');assert.equal(geometry.pointerEvents,'none');
   assert.ok(geometry.note.bottom<=geometry.stage.bottom+1,'description must stay inside the hero');
   assert.ok(geometry.note.right<=width+1,'description must not be clipped');
   assert.ok(geometry.pixels<=8010000,'backing canvas has a bounded memory footprint');
   if(width>=1366&&height>=768&&mode!=='both')assert.ok(geometry.stage.height<=height-geometry.stage.y+1,'single-language desktop hero fits the first screen');
  }
  await root.screenshot({path:`test-results/daily-math/layout-${width}x${height}.png`});
  await dateLink.click({trial:true});
  await page.locator('[data-math-source]').click({trial:true});
 }
 // Descriptions and source links remain accessible above the decorative canvas.
 await page.setViewportSize({width:1440,height:1000});await page.clock.runFor(32);
 await page.clock.resume();
 await page.addScriptTag({path:require.resolve('axe-core/axe.min.js')});
 assert.deepEqual(await page.evaluate(async()=>{const result=await axe.run(document.querySelector('[data-daily-math]'),{runOnly:{type:'tag',values:['wcag2a','wcag2aa','wcag21aa']}});return result.violations;}),[]);
 await page.locator('.hero-actions .lime-button').click();assert.ok(page.url().endsWith('#recent'));
 assert.deepEqual(errors,[]);
 // End of stock: clear the old topic rather than loop it or call it today's entry.
 const exhausted=addDays(scenes.at(-1).date,1);
 await page.clock.setSystemTime(new Date(exhausted+'T04:00:00Z'));await page.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 await page.waitForFunction(date=>document.querySelector('[data-daily-math]').dataset.date===date,exhausted);
 assert.equal(await root.getAttribute('data-scene'),'');assert.equal(await page.locator('[data-math-expression]').count(),0);
 assert.ok(await page.locator('.daily-math-note a[href="/math/"]').isVisible());
 assert.ok(await root.locator('canvas').evaluate(c=>c.getContext('2d').getImageData(0,0,c.width,c.height).data.every(value=>value===0)),'the background clears when the schedule runs out');
 // A failed request must not leave the previous day's content on screen.
 await page.route('**/assets/daily-math/2026-10-25.json',route=>route.abort());
 await page.clock.setSystemTime(new Date('2026-10-25T04:00:00Z'));await page.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 await page.waitForFunction(()=>document.querySelector('[data-daily-math]').dataset.date==='2026-10-25');
 assert.equal(await root.getAttribute('data-scene'),'');
 await page.unroute('**/assets/daily-math/2026-10-25.json');
 await page.goto('http://localhost:4236/math/2026-10-06/');await page.waitForFunction(()=>document.querySelector('[data-daily-math]').dataset.scene==='fourier');
 await page.clock.runFor(32);
 await page.addScriptTag({path:require.resolve('axe-core/axe.min.js')});
 assert.deepEqual(await page.evaluate(async()=>{const result=await axe.run(document.querySelector('[data-daily-math]'),{runOnly:{type:'tag',values:['wcag2a','wcag2aa','wcag21aa']}});return result.violations;}),[]);
 const archived=await canvas();await page.clock.runFor(800);
 assert.notEqual(await canvas(),archived,'dated entries animate with reduced motion and legacy static settings');
 assert.equal(await page.locator('[data-math-appearance],[data-math-motion]').count(),0,'dated entries have no appearance settings');
 assert.equal(await page.locator('[data-math-related] a').first().getAttribute('href'),'/blog/fast-matrix-vector-products.html');
 await page.clock.setSystemTime(new Date('2028-02-29T04:00:00Z'));await page.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 assert.equal(await page.locator('[data-daily-math]').getAttribute('data-date'),'2026-10-06','an archived entry never follows the current day');
 // The real recent archive contains only the build's last 30 published entries.
 // Turning the browser clock back cannot restore rows already omitted at build time.
 const archiveDate=dateInfo().date;
 await page.clock.setSystemTime(new Date(archiveDate+'T04:00:00Z'));await page.goto('http://localhost:4236/math/');
 const listedDates=await page.locator('[data-entry-date]').evaluateAll(rows=>rows.map(row=>row.dataset.entryDate));
 await expect(page.locator('[data-entry-date]:visible')).toHaveCount(listedDates.filter(date=>date<=archiveDate).slice(0,30).length);
 assert.deepEqual(await page.locator('[data-entry-date]:visible').evaluateAll(rows=>rows.map(row=>row.dataset.entryDate)),listedDates.filter(date=>date<=archiveDate).slice(0,30),'recent archive filters available rows and limits published history to 30 entries');
 // Exercise time filtering against a fixed, cross-year catalogue using the real
 // renderer and browser module. Its coverage does not shrink as today's build ages.
 const archiveEntries=Array.from({length:40},(_,i)=>({date:addDays('2030-12-01',i),en:`Topic ${i+1}`,zh:`主题 ${i+1}`}));
 const fixture=await browser.newPage();
 await fixture.clock.install({time:new Date('2030-12-03T04:00:00Z')});
 await fixture.clock.pauseAt(new Date('2030-12-03T04:01:00Z'));
 await fixture.route('http://localhost:4236/math/**',route=>{
  const year=new URL(route.request().url()).pathname==='/math/2030/'?'2030':undefined;
  return route.fulfill({contentType:'text/html',body:`<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Archive date fixture</title></head><body>${mathArchive(archiveEntries,'2030-12-30',year)}<script type="module" src="/assets/math-archive.js"></script></body></html>`});
 });
 const visibleDates=()=>fixture.locator('[data-entry-date]:visible').evaluateAll(rows=>rows.map(row=>row.dataset.entryDate));
 await fixture.goto('http://localhost:4236/math/');
 await expect.poll(visibleDates).toEqual(['2030-12-03','2030-12-02','2030-12-01']);
 assert.equal(await fixture.locator('[data-entry-date="2030-12-04"]').isVisible(),false,'future prepared entries stay hidden');
 assert.equal(await fixture.locator('[data-math-year="2031"]').isVisible(),false,'future year links stay hidden');
 await fixture.clock.setSystemTime(new Date('2030-11-30T04:00:00Z'));await fixture.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 await expect(fixture.locator('[data-entry-date]:visible')).toHaveCount(0);
 await expect(fixture.locator('[data-math-archive-empty]')).toBeVisible();
 await fixture.clock.setSystemTime(new Date('2030-12-31T15:59:59Z'));await fixture.evaluate(()=>window.dispatchEvent(new Event('pageshow')));
 await expect.poll(visibleDates).toEqual(archiveEntries.filter(entry=>entry.date<='2030-12-31').slice(-30).reverse().map(entry=>entry.date));
 assert.equal(await fixture.locator('[data-math-year="2031"]').isVisible(),false);
 await fixture.clock.runFor(1100);
 await expect.poll(visibleDates).toEqual(archiveEntries.filter(entry=>entry.date<='2031-01-01').slice(-30).reverse().map(entry=>entry.date));
 await expect(fixture.locator('[data-math-year="2031"]')).toBeVisible();
 assert.equal(await fixture.locator('[data-entry-date="2031-01-02"]').isVisible(),false,'midnight reveals only the newly published date');
 await fixture.goto('http://localhost:4236/math/2030/');
 await expect(fixture.locator('[data-entry-date]:visible'),'year archives retain their complete published year').toHaveCount(31);
 await fixture.close();
 await page.clock.setSystemTime(new Date('2026-10-08T04:00:00Z'));
 await page.goto('http://localhost:4236/');await page.waitForFunction(()=>document.querySelector('[data-daily-math]').dataset.scene==='standing');
 const returned=await canvas();await page.clock.runFor(800);
 assert.notEqual(await canvas(),returned,'homepage animation continues after visiting the archive');
 assert.equal(await page.locator('[data-math-copy]').count(),1,'homepage loads one topic, independent of library size');
 // JavaScript-disabled readers retain a useful topic and source.
 const staticPage=await browser.newPage({javaScriptEnabled:false});await staticPage.goto('http://localhost:4236/');
 const built=JSON.parse(await staticPage.locator('[data-math-entry]').textContent());
 if(scenes.some(t=>t.date===built.date)){
  assert.ok(await staticPage.locator('[data-math-copy] [data-math-description]').textContent());
  assert.ok(await staticPage.locator('[data-math-copy] [data-math-reading]').isVisible());
  assert.equal(await staticPage.locator('[data-math-expression]:visible mjx-container[display="true"]:visible').count(),1);
  assert.ok(await staticPage.locator('[data-math-source]').isVisible());
  assert.equal(await staticPage.locator('a:has(time[data-math-date])').getAttribute('href'),`/math/${built.date}/`);
 }else assert.ok(await staticPage.locator('.daily-math-note a[href="/math/"]').isVisible());
 await staticPage.goto('http://localhost:4236/math/2026-10-06/');
 assert.equal(await staticPage.locator('[data-math-expression]:visible mjx-container[display="true"]:visible').count(),1,'display typesetting works without JavaScript');
 assert.ok(await staticPage.locator('.math-diagram img').isVisible());
 assert.ok(await staticPage.locator('[data-math-source]').isVisible());
 assert.ok(await staticPage.locator('.math-controls').isHidden());
 assert.deepEqual(errors,[]);
 console.log('Daily mathematics passed: animated homepage, dated animation with keyboard seeking, viewport and document pauses, all scheduled drawings, midnight rollover, dated archives, internal reading links, bilingual responsive layout, accessibility, and no-JS fallback.');
}finally{await browser.close();server.close();}
