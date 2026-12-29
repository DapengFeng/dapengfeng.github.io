import {dateInfo} from './daily-math.js';

import {drawDailyConstruction,initialTime} from './daily-math-drawings.js';
import {renderers} from './daily-math-models.js';

const root=document.querySelector('[data-daily-math]');
if(root){
 const initial=JSON.parse(root.querySelector('[data-math-entry]').textContent);
 const setScene=mountAnimation(root);
 if(root.hasAttribute('data-math-fixed-date')){
  root.dataset.date=initial.date;
  root.dataset.scene=initial.id;
  setScene(initial);
 }else mountDailyNote(root,initial,setScene);
}

function mountDailyNote(root,initial,setScene){
 const header=document.querySelector('.lab-header');
 if(header)new ResizeObserver(()=>{
  root.style.setProperty('--home-header-height',header.getBoundingClientRect().height+'px');
 }).observe(header);
 const note=root.querySelector('.daily-math-note');
 const cache=new Map(initial.id?[[initial.date,{...initial,html:note.innerHTML}]]:[]);
 const empty='<div class="daily-math-identity"><h2 id="daily-math-title"><a href="/math/">'+window.LabI18n.bi('Mathematics archive','数学往期')+'</a></h2></div>';
 let timer,controller,pendingDate;
 function show(entry,date){
  root.dataset.date=date;
  root.dataset.scene=entry?.id||'';
  note.innerHTML=entry?.html||empty;
  setScene(entry);
 }
 async function selectDate(){
  clearTimeout(timer);
  const {date,nextChangeAt}=dateInfo();
  timer=setTimeout(selectDate,Math.min(3600000,Math.max(100,nextChangeAt-Date.now()+30)));
  if(pendingDate===date||(root.dataset.date===date&&root.dataset.scene))return;
  controller?.abort();pendingDate=null;
  if(cache.has(date)){
   if(initial.date===date&&!root.dataset.date){
    // The initial formula and caption have already been typeset.
    root.dataset.date=date;root.dataset.scene=initial.id;setScene(initial);
   }else show(cache.get(date),date);
   return;
  }
  controller=new AbortController();
  const {signal}=controller;
  pendingDate=date;
  show(null,date); // Never leave yesterday's image beside today's date.
  try{
   const response=await fetch(`/assets/daily-math/${date}.json`,{signal,cache:'no-cache'});
   if(!response.ok)return;
   const entry=await response.json();
   if(signal.aborted||entry.date!==date||!entry.id||!renderers.includes(entry.renderer)||typeof entry.html!=='string')return;
   cache.set(date,entry);
   if(cache.size>4)cache.delete(cache.keys().next().value);
   show(entry,date);
  }catch{
   // The archive remains available. Retry on return or at the next hourly check.
  }finally{if(!signal.aborted)pendingDate=null;}
 }
 document.addEventListener('visibilitychange',()=>{if(!document.hidden)selectDate();});
 window.addEventListener('pagehide',()=>{controller?.abort();pendingDate=null;clearTimeout(timer);});
 window.addEventListener('pageshow',selectDate);
 selectDate();
}

function mountAnimation(root){
 const canvas=root.querySelector('canvas'),ctx=canvas.getContext('2d');
 if(!ctx)return ()=>{root.dataset.rendered='true';};
 const controls=root.querySelector('.math-controls');
 const diagram=controls?canvas.parentElement:root;
 const slider=controls?.querySelector('input'),toggle=controls?.querySelector('button');
 const ink={
  line(points,color,width,fill){
   ctx.beginPath();
   points.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));
   if(fill){ctx.closePath();ctx.fillStyle=fill;ctx.fill();}
   ctx.strokeStyle=color;ctx.lineWidth=width;ctx.stroke();
  },
  dot([x,y],color,r){
   ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fillStyle=color;ctx.fill();
  },
  label([x,y],text,color,align='left'){
   ctx.font='16px ui-monospace, monospace';ctx.textAlign=align;ctx.fillStyle=color;
   ctx.fillText(text,x,y);
  }
 };
 // Scrub the current time window. Independent periods keep running smoothly
 // when the thumb returns to the start of the next window.
 let entry,time,span,offset=0,visible=false,playing=true,last=0,frame;
 function draw(){
  const {width,height}=diagram.getBoundingClientRect();
  if(!width||!height)return;
  const dpr=Math.min(devicePixelRatio||1,2,Math.sqrt(8000000/(width*height)));
  if(canvas.width!==Math.round(width*dpr)||canvas.height!==Math.round(height*dpr)){
   canvas.width=Math.round(width*dpr);canvas.height=Math.round(height*dpr);
  }
  ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.clearRect(0,0,width,height);
  if(!entry)return;
  ctx.lineJoin='round';
  if(controls){
   drawDailyConstruction(ink,width,height,entry.renderer,time);
   slider.value=(time-offset)/span*slider.max;
   return;
  }
  // The homepage scene fills the hero independently of the two text columns.
  ctx.fillStyle='#a5bf8a18';
  for(let x=20;x<width;x+=48)for(let y=24;y<height;y+=48)ctx.fillRect(x,y,1.2,1.2);
  const compact=width<=960;
  const w=compact?Math.max(620,width*1.35):Math.max(width*.94,Math.min(height*1.65,width*1.14));
  const h=w/1.8;
  const centerX=width*(compact?.56:.61),centerY=compact?Math.min(height*.32,260):height*.40;
  ctx.save();
  ctx.translate(centerX-w/2,centerY-h/2);
  drawDailyConstruction(ink,w,h,entry.renderer,time);
  ctx.restore();
 }
 function tick(now){
  if(!last||now-last>=1000/30){
   if(last)time+=Math.min(now-last,100)*.00045;
   if(time>offset+span)offset+=span;
   last=now;draw();
  }
  frame=requestAnimationFrame(tick);
 }
 function sync(){
  cancelAnimationFrame(frame);
  last=0;
  if(entry&&playing&&visible&&!document.hidden)frame=requestAnimationFrame(tick);
  if(!controls)return;
  toggle.querySelector('[data-pause]').hidden=!playing;
  toggle.querySelector('[data-play]').hidden=playing;
 }
 toggle?.addEventListener('click',()=>{playing=!playing;sync();});
 slider?.addEventListener('input',()=>{
  playing=false;sync();
  time=offset+Number(slider.value)/slider.max*span;
  draw();
 });
 new ResizeObserver(draw).observe(diagram);
 new IntersectionObserver(entries=>{visible=entries.at(-1).isIntersecting;sync();}).observe(diagram);
 document.addEventListener('visibilitychange',sync);
 window.addEventListener('pagehide',()=>cancelAnimationFrame(frame));
 window.addEventListener('pageshow',sync);
 return scene=>{
  entry=scene;
  if(entry){
   time=initialTime(entry.renderer);
   span=entry.renderer==='fourier'?Math.PI*2:Math.PI*2/.35;
   offset=0;
  }
  draw();
  if(controls){
   diagram.querySelector('img').hidden=true;
   canvas.hidden=controls.hidden=false;
  }
  root.dataset.rendered='true';
  sync();
 };
}
