import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import {once} from 'node:events';
import {createRequire} from 'node:module';
import {chromium} from '@playwright/test';
import sharp from 'sharp';
import {serve} from '../scripts/serve.mjs';
import {chromiumExecutable} from './browser-options.mjs';

const require=createRequire(import.meta.url);
const server=serve(0);
if(!server.listening)await once(server,'listening');
const url=`http://localhost:${server.address().port}/blog/human-memory-systems.html`;
const browser=await chromium.launch({executablePath:chromiumExecutable(),headless:true,args:['--no-sandbox','--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const selector='[data-brain-viewer]';
const state=(page,value)=>page.waitForFunction(({selector,value})=>document.querySelector(selector)?.dataset.brainState===value,{selector,value},{timeout:90000});
const settled=page=>page.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve))));
const screenshotStyle='.lab-header,.article-action-dock,.site-skip,.article-progress{visibility:hidden!important}';
await fs.mkdir('test-results/brain',{recursive:true});

async function assertPoster(page){
 const poster=page.locator(`${selector} .brain-poster`);
 await poster.scrollIntoViewIfNeeded();
 await poster.evaluate(image=>image.decode());
 assert.equal(await poster.isVisible(),true,'fallback must retain a visible anatomical image');
 assert.ok(await poster.evaluate(image=>image.naturalWidth>200),'fallback must load a real local image');
 for(const button of await page.locator(`${selector} button`).all()){
  assert.ok(await button.isDisabled()||!await button.isVisible(),'inactive model controls must not appear operable');
 }
}

async function touchDrag(session,from,to){
 await session.send('Input.dispatchTouchEvent',{type:'touchStart',touchPoints:[{x:from.x,y:from.y}]});
 for(let i=1;i<=10;i++){
  await session.send('Input.dispatchTouchEvent',{type:'touchMove',touchPoints:[{x:from.x+(to.x-from.x)*i/10,y:from.y+(to.y-from.y)*i/10}]});
  await new Promise(resolve=>setTimeout(resolve,20));
 }
 await session.send('Input.dispatchTouchEvent',{type:'touchEnd',touchPoints:[]});
}

try{
 const page=await browser.newPage({viewport:{width:1440,height:1000}}),errors=[],requests=[];
 page.on('pageerror',error=>errors.push(error.message));
 page.on('request',request=>requests.push(request.url()));
 await page.addInitScript(()=>localStorage.setItem('feng-language','zh'));
 await page.goto(url);
 await page.evaluate(()=>document.fonts.ready);
 assert.equal(await page.locator(selector).count(),1);
 assert.ok(!requests.some(path=>/brain-renderer\.js|brain-mesh\.(json|bin)/.test(path)),'3D code and mesh must remain deferred before reaching the figure');
 const root=page.locator(selector),stage=root.locator('.brain-stage'),canvas=stage.locator('canvas');
 await stage.scrollIntoViewIfNeeded();await state(page,'ready');await settled(page);
 assert.ok(requests.some(path=>new URL(path).pathname.endsWith('/brain-mesh.bin.gz')),'supported browsers must download the compressed mesh');
 assert.ok(!requests.some(path=>new URL(path).pathname.endsWith('/brain-mesh.bin')),'the compressed path must not also download the raw mesh');
 assert.equal(await root.getAttribute('data-view'),'location');
 assert.equal(await root.locator('[data-brain-view=location]').getAttribute('aria-pressed'),'true');
 assert.equal(await root.locator('.brain-poster').isVisible(),false);
 const location=await canvas.screenshot();
 assert.ok((await sharp(location).stats()).channels.some(channel=>channel.stdev>10),'WebGL must draw visible geometry, not a blank canvas');
 await root.screenshot({path:'test-results/brain/location-desktop.png',style:screenshotStyle});

 const opacity=root.locator('[data-brain-opacity]');
 assert.equal(await root.locator('[data-brain-side]:visible').count(),2);
 const initialScale=await root.locator('.brain-ruler').evaluate(e=>e.getBoundingClientRect().width);
 await opacity.press('Home');await settled(page);
 assert.equal(await root.locator('[data-brain-percent]').textContent(),'0%');
 assert.notDeepEqual(await canvas.screenshot(),location,'fading the cortex should reveal isolated hippocampi');
 await opacity.press('End');await settled(page);
 assert.equal(await root.locator('[data-brain-percent]').textContent(),'100%');
 assert.equal(await root.locator('.brain-ruler').evaluate(e=>e.getBoundingClientRect().width),initialScale);
 for(const view of ['surface','hippocampus']){
  await root.locator(`[data-brain-view=${view}]`).click();
  await page.waitForFunction(view=>document.querySelector('[data-brain-viewer]').dataset.view===view,view);
  await settled(page);
  assert.equal(await root.locator(`[data-brain-view=${view}]`).getAttribute('aria-pressed'),'true');
  assert.notDeepEqual(await canvas.screenshot(),location,`${view} must change the rendered anatomy`);
  await root.screenshot({path:`test-results/brain/${view}-desktop.png`,style:screenshotStyle});
 }

 await canvas.focus();await canvas.press('Home');await settled(page);
 assert.equal(await root.getAttribute('data-view'),'location');
 assert.equal(await opacity.inputValue(),'32');
 const initialYaw=Number(await root.getAttribute('data-yaw'));
 await canvas.press('ArrowRight');
 await page.waitForFunction(yaw=>Number(document.querySelector('[data-brain-viewer]').dataset.yaw)!==yaw,initialYaw);
 await canvas.press('+');
 await page.waitForFunction(()=>Number(document.querySelector('[data-brain-viewer]').dataset.zoom)>1);
 await settled(page);
 const zoomedScale=await root.locator('.brain-ruler').evaluate(e=>e.getBoundingClientRect().width);
 assert.ok(Math.abs(zoomedScale/initialScale-1.18)<.01,'the ruler must track magnification');
 await root.locator('[data-brain-out]').click();await settled(page);
 assert.ok(Math.abs(Number(await root.getAttribute('data-zoom'))-1)<.02,'zoom-out reverses one zoom-in step');
 await root.locator('[data-brain-in]').click();await settled(page);
 assert.ok(Number(await root.getAttribute('data-zoom'))>1);
 await root.locator('[data-brain-reset]').click();await settled(page);
 assert.equal(Number(await root.getAttribute('data-zoom')),1);
 assert.equal(Number(await root.getAttribute('data-yaw')),initialYaw);

 await page.evaluate(()=>scrollTo(0,0));await page.waitForTimeout(150);
 const frames=await root.getAttribute('data-frames');await page.waitForTimeout(200);
 assert.equal(await root.getAttribute('data-frames'),frames,'an offscreen model must not keep rendering');

 for(const width of [1440,768,390,320]){
  await page.setViewportSize({width,height:1000});
  for(const language of ['en','zh','both']){
   await page.locator(`[data-language-choice=${language}]`).click();
   await stage.scrollIntoViewIfNeeded();await settled(page);
   await page.waitForFunction(()=>{
    const root=document.querySelector('[data-brain-viewer]'),box=root.querySelector('.brain-stage').getBoundingClientRect();
    return Math.abs(root.brainViewer.camera.aspect-box.width/box.height)<.001;
   });
   assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),`page width ${width}/${language}`);
   assert.ok(await root.evaluate(element=>element.scrollWidth<=element.clientWidth+1),`model width ${width}/${language}`);
   assert.ok(await canvas.evaluate(element=>element.getBoundingClientRect().width>200),`usable canvas width ${width}/${language}`);
   if(language!=='both')assert.equal(await root.locator(`[data-lang=${language==='en'?'zh':'en'}]:visible`).count(),0);
  }
  await page.evaluate(()=>document.activeElement?.blur());
  await root.screenshot({path:`test-results/brain/both-${width}.png`,style:screenshotStyle});
 }
 await page.addScriptTag({path:require.resolve('axe-core/axe.min.js')});
 const audit=await page.evaluate(()=>axe.run(document.querySelector('[data-brain-viewer]'),{runOnly:{type:'tag',values:['wcag2a','wcag2aa','wcag21aa']}}));
 assert.deepEqual(audit.violations.map(({id,nodes})=>({id,targets:nodes.map(node=>node.target)})),[]);
 assert.deepEqual(errors,[]);

 // Real browser touch routing: horizontal motion rotates, vertical motion scrolls.
 const mobileContext=await browser.newContext({viewport:{width:390,height:844},isMobile:true,hasTouch:true});
 const mobile=await mobileContext.newPage();await mobile.goto(url);
 await mobile.locator(`${selector} .brain-stage`).scrollIntoViewIfNeeded();await state(mobile,'ready');
 await mobile.locator(`${selector} .brain-stage`).evaluate(element=>element.scrollIntoView({block:'center'}));await settled(mobile);
 const session=await mobileContext.newCDPSession(mobile);
 let box=await mobile.locator(`${selector} canvas`).boundingBox();
 const yaw=Number(await mobile.locator(selector).getAttribute('data-yaw'));
 await touchDrag(session,{x:box.x+box.width*.3,y:box.y+box.height*.5},{x:box.x+box.width*.7,y:box.y+box.height*.5});
 await mobile.waitForFunction(yaw=>Number(document.querySelector('[data-brain-viewer]').dataset.yaw)!==yaw,yaw);
 box=await mobile.locator(`${selector} canvas`).boundingBox();
 const scrollBefore=await mobile.evaluate(()=>scrollY);
 await touchDrag(session,{x:box.x+box.width*.5,y:box.y+box.height*.65},{x:box.x+box.width*.5,y:box.y+box.height*.65-140});
 await mobile.waitForFunction(before=>Math.abs(scrollY-before)>40,scrollBefore);
 await mobileContext.close();

 // A context loss can occur after successful rendering; the static explanation remains useful.
 await stage.scrollIntoViewIfNeeded();
 await root.evaluate(element=>{
  window.brainTestContext=element.brainViewer.renderer.getContext().getExtension('WEBGL_lose_context');
  window.brainTestContext.loseContext();
 });
 await state(page,'fallback');await assertPoster(page);
 await page.waitForTimeout(100);await page.evaluate(()=>window.brainTestContext.restoreContext());
 await state(page,'ready');await settled(page);
 assert.equal(await root.locator('.brain-poster').isVisible(),false);
 assert.ok((await sharp(await canvas.screenshot()).stats()).channels.some(channel=>channel.stdev>10),'context restoration must redraw the model');

 const noJS=await browser.newPage({javaScriptEnabled:false,viewport:{width:390,height:844}});
 await noJS.goto(url);await assertPoster(noJS);await noJS.close();
 // Compatibility and optional shading must not prevent the anatomy from rendering.
 for(const scenario of ['raw-mesh','missing-occlusion','batched-visibility']){
  const compatible=await browser.newPage({viewport:{width:390,height:844}}),downloads=[],compatibilityErrors=[];
  let occlusionBlocked=false;
  compatible.on('request',request=>downloads.push(new URL(request.url()).pathname));
  compatible.on('pageerror',error=>compatibilityErrors.push(error.message));
  if(scenario==='raw-mesh')await compatible.addInitScript(()=>Object.defineProperty(globalThis,'DecompressionStream',{value:undefined,configurable:true}));
  else if(scenario==='missing-occlusion')await compatible.route('**/assets/content/memory/brain-occlusion.bin*',route=>{
   occlusionBlocked=true;
   return route.fulfill({status:404,body:'Missing optional shading'});
  });
  else await compatible.addInitScript(()=>{
   // Reproduce the exit and re-entry Chromium can deliver together during a tall screenshot.
   window.IntersectionObserver=class extends IntersectionObserver {
    constructor(notify,options){
     super((entries,observer)=>{
      const latest=entries.at(-1);
      if(latest.target.matches('.brain-stage')&&latest.isIntersecting){
       window.brainVisibilityBatched=true;
       notify([{target:latest.target,isIntersecting:false},latest],observer);
      }else notify(entries,observer);
     },options);
    }
   };
  });
  await compatible.goto(url);await compatible.locator(`${selector} .brain-stage`).scrollIntoViewIfNeeded();
  await state(compatible,'ready');await settled(compatible);
  if(scenario==='raw-mesh'){
   assert.ok(downloads.some(path=>path.endsWith('/brain-mesh.bin')),'without DecompressionStream, fetch the raw mesh');
   assert.ok(!downloads.some(path=>path.endsWith('/brain-mesh.bin.gz')),'unsupported decompression must not fetch gzip data');
  }else if(scenario==='missing-occlusion')assert.equal(occlusionBlocked,true,'exercise a real missing-occlusion response');
  else{
   await compatible.waitForFunction(()=>window.brainVisibilityBatched);
   await compatible.locator(`${selector} canvas`).press('+');await settled(compatible);
   assert.ok(Number(await compatible.locator(selector).getAttribute('data-zoom'))>1,'a stage that re-entered in the same batch must still redraw');
  }
  assert.equal(await compatible.locator(`${selector} .brain-poster`).isVisible(),false,`${scenario} must retain the interactive model`);
  assert.ok((await sharp(await compatible.locator(`${selector} canvas`).screenshot()).stats()).channels.some(channel=>channel.stdev>10),`${scenario} must draw visible anatomy`);
  assert.deepEqual(compatibilityErrors,[]);
  await compatible.close();
 }
 for(const failure of ['webgl','asset']){
  const fallback=await browser.newPage({viewport:{width:390,height:844}});
  if(failure==='webgl')await fallback.addInitScript(()=>{
   const getContext=HTMLCanvasElement.prototype.getContext;
   HTMLCanvasElement.prototype.getContext=function(type,...args){return /^(webgl|experimental-webgl)/.test(type)?null:getContext.call(this,type,...args);};
  });
  else await fallback.route('**/assets/content/memory/brain-mesh.*',route=>route.fulfill({status:404,body:'Missing model'}));
  await fallback.goto(url);await fallback.locator(selector).scrollIntoViewIfNeeded();await state(fallback,'fallback');
  await assertPoster(fallback);await fallback.close();
 }
 console.log('Brain model passed: deferred real WebGL, compressed/raw mesh loading, optional-shading failure, three views, keyboard and zoom, touch rotation/native scrolling, four widths and three languages, accessibility, context restoration, and no-JavaScript/GPU/asset fallbacks. Screenshots: test-results/brain/.');
}finally{await browser.close();server.close();}
