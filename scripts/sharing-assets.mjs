import sharp from 'sharp';
import QRCode from 'qrcode';
import path from 'node:path';
import {site,categories,escape as e} from './config.mjs';
import {sharePaths} from './sharing.mjs';
import {articleImage} from './illustrations.mjs';
import {seal} from './profile.mjs';
import {art} from './templates.mjs';

const ink='#091610', gold='#ebc487', paper='#fff6e4', jade='#9cd3bc', muted='#c5d6ca';
const host=new URL(site.url).hostname;
const bilingual=(en,zh,mode='both')=>mode==='en'?en:mode==='zh'?zh:en+'   /   '+zh;
export function sectionName(post,mode){
 const category=categories.find(c=>c.id===post.category);
 return bilingual(category.en,category.name,mode);
}

// The only permitted inputs are a locally generated plate or the author's local cover.
export function localArt(src){
 const plate=src.startsWith('/assets/plates/');
 const prefix=plate?'/assets/plates/':'/assets/content/';
 if(!src.startsWith(prefix))throw Error('Sharing images must be local');
 const root=path.resolve(plate?'dist/assets/plates':'content/assets');
 const input=path.resolve(root,src.slice(prefix.length));
 if(!input.startsWith(root+path.sep))throw Error('Invalid share cover path');
 return {input,photo:!plate};
}

export function postArt(post){
 const src=articleImage(post);
 if(src)return localArt(src);
 // New notes without a plate retain the library's fallback illustration.
 return {input:Buffer.from(art(post.art,post.slug+'-share').replace('<svg ', '<svg xmlns="http://www.w3.org/2000/svg" width="804" height="310" '))};
}

// Pango measures actual glyphs and line breaks. Keep titles and abstracts intact
// in all three editions, including mixed Latin and Chinese and long identifiers.
async function textLayer(text,width,size,color=paper,bold=false){
 const font=`Noto Serif CJK SC ${bold?'Bold ':''}${size}`;
 // Keep a few characters together so a trailing glyph cannot form a line by itself.
 const copy=text.replace(/[\p{Script=Han}]{4}[。？！]?$/u,end=>Array.from(end).join('\u2060'));
 const {data,info}=await sharp({text:{text:`<span foreground="${color}">${e(copy)}</span>`,font,width,rgba:true,wrap:'word-char',spacing:3}})
   .raw().toBuffer({resolveWithObject:true});
 return {input:data,raw:{width:info.width,height:info.height,channels:info.channels}};
}

async function typeset(lines,left,top,width,height){
 for(let step=0;step<=10;step++){
  const scale=1-step/20;
  const blocks=await Promise.all(lines.map(({text,size,color,bold})=>textLayer(text,width,Math.round(size*scale),color,bold)));
  const used=blocks.reduce((y,b,i)=>y+b.raw.height+(lines[i].gap||0),0);
  if(used>height||blocks.some(b=>b.raw.width>width+3))continue;
  let y=top+Math.round((height-used)/2);
  return blocks.map((b,i)=>{
   y+=lines[i].gap||0;
   const layer={...b,left,top:y};
   y+=b.raw.height;
   return layer;
  });
 }
 throw Error('Sharing text exceeds layout bounds: '+lines[0].text);
}

async function picture({input,photo},left,top,width,height){
 const {data,info}=await sharp(input).resize(width,height,{fit:photo?'cover':'inside'}).png().toBuffer({resolveWithObject:true});
 return {input:data,blend:photo?'over':'lighten',left:left+Math.round((width-info.width)/2),top:top+Math.round((height-info.height)/2)};
}

// Link previews and portrait posters share a masthead, author seal and two rules.
async function frame(width,height,rule,kicker,mode='both'){
 const margin=54, size=52;
 const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}">
  <rect width="100%" height="100%" fill="${ink}"/>
  ${seal.replace('<svg ',`<svg x="${margin}" y="34" width="${size}" height="${size}" `)}
  <path d="M${margin} 116H${width-margin}M${margin} ${rule}H${width-margin}" stroke="#52634d"/>
  <path d="M${margin} 116h52M${margin} ${rule}h52" stroke="${gold}" stroke-width="2"/>
 </svg>`;
 const name=await textLayer(bilingual(site.author,site.authorZh,mode),460,34);
 const meta=await textLayer(kicker,width-600,23,gold);
 return [sharp(Buffer.from(svg)),[
  {...name,left:margin+size+18,top:60-Math.round(name.raw.height/2)},
  {...meta,left:width-margin-meta.raw.width,top:60-Math.round(meta.raw.height/2)}
 ]];
}

export async function linkPreview({visual,kicker,lines,footer}){
 const [base,layers]=await frame(1200,630,532,kicker);
 if(lines){
  layers.push(...await typeset(lines,54,142,516,364));
  layers.push(await picture(visual,598,130,548,388));
 }else{
  layers.push(await picture(visual,54,125,1092,398));
 }
 const domain=await textLayer(host,292,23,muted);
 layers.push({...domain,left:1146-domain.raw.width,top:580-Math.round(domain.raw.height/2)});
 layers.push(...await typeset([{text:footer,size:24,color:jade}],54,543,765,74));
 return base.composite(layers).png().toBuffer();
}

export async function renderShareAssets(post,write){
 const paths=sharePaths(post),url=site.url+post.url;
 // A whole number of pixels per module preserves the quiet zone at the final size.
 const qr=scale=>QRCode.toBuffer(url,{type:'png',errorCorrectionLevel:'M',margin:4,scale,color:{dark:'#101c15',light:'#ffffff'}});
 await write(paths.qr.slice(1),await qr(8));
 const code=await qr(4),{width}=await sharp(code).metadata();
 const visual=await picture(postArt(post),54,138,792,392);
 const domain=await textLayer(host,510,27,muted);
 for(const mode of ['en','zh','both']){
  const [base,layers]=await frame(900,1200,939,post.date.replaceAll('-','.'),mode);
  const lines=[
   {text:sectionName(post,mode),size:24,color:gold},
   ...(mode==='zh'?[]:[{text:post.titleEn,gap:24,size:mode==='both'?42:52,bold:true}]),
   ...(mode==='en'?[]:[{text:post.title,gap:mode==='both'?14:24,size:mode==='both'?36:54,bold:true}]),
   ...(mode==='zh'?[]:[{text:post.cardDescriptionEn||post.descriptionEn,gap:24,size:mode==='both'?26:30,color:muted}]),
   ...(mode==='en'?[]:[{text:post.cardDescription||post.description,gap:mode==='both'?10:24,size:mode==='both'?26:30,color:muted}])
  ];
  layers.push(visual,...await typeset(lines,54,546,792,368));
  const action=await textLayer(bilingual('Scan to read','扫码阅读全文',mode),540,32,jade);
  layers.push({...action,left:54,top:1018},{...domain,left:54,top:1083},{input:code,left:846-width,top:1068-Math.floor(width/2)});
  await write(paths.poster(mode).slice(1),await base.composite(layers).png().toBuffer());
 }
}
