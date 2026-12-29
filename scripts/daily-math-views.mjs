import {drawDailyConstruction,initialTime} from '../src/scripts/daily-math-drawings.js';
import {pair} from './i18n.mjs';
import {plate,artwork} from './illustrations.mjs';
import {signature} from './signature.mjs';
import {escape as e} from './config.mjs';
import {renderDisplayMath,renderInlineMathText} from './math.mjs';
export const mathHead='<link rel="stylesheet" href="/assets/math.css"><link rel="stylesheet" href="/assets/daily-math.css">';
export const mathScript='<script type="module" src="/assets/surface.js"></script>';
const richPair=(en,zh)=>`<span class="i18n"><span data-lang="en" lang="en">${renderInlineMathText(en)}</span><span data-lang="zh" lang="zh-CN">${renderInlineMathText(zh)}</span></span>`;
function furtherReading(t){
 const links=t.related||[];
 if(!links.length)return '';
 return `<div class="daily-math-related" data-math-related><span>${pair('Read on','延伸阅读')}</span>${links.map(link=>`<a href="${e(link.url)}">${pair(link.en,link.zh)}</a>`).join('')}</div>`;
}
// Static and interactive diagrams use the same projection, colours and sample time.
export function mathPlate(t){
 const shapes=[];
 const n=x=>Math.round(100*x)/100;
 const ink={
  line(points,color,width,fill){
   if(!points.length)return;
   const path=points.map(([x,y])=>`${n(x)},${n(y)}`).join(' ');
   shapes.push(`<${fill?'polygon':'polyline'} points="${path}" stroke="${color}" stroke-width="${width}" fill="${fill||'none'}"/>`);
  },
  dot([x,y],color,r){
   shapes.push(`<circle cx="${n(x)}" cy="${n(y)}" r="${n(r)}" fill="${color}"/>`);
  },
  label([x,y],text,color,align){
   shapes.push(`<text x="${n(x)}" y="${n(y)}" fill="${color}" text-anchor="${align==='center'?'middle':'start'}">${e(String(text))}</text>`);
  }
 };
 drawDailyConstruction(ink,450,250,t.renderer,initialTime(t.renderer));
 if(!shapes.length||shapes.some(shape=>/NaN|Infinity/.test(shape)))throw Error('Invalid daily diagram: '+t.id);
 return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 450 250" font-family="monospace" font-size="16" stroke-linejoin="round">${shapes.join('')}</svg>`;
}

const diagram=t=>`<img src="/assets/daily-math/${t.date}.svg" alt="" width="450" height="250">`;
const dateStamp=t=>`<time data-math-date datetime="${t.date}">${t.date.replaceAll('-','.')}</time>`;
const description=t=>`<p data-math-description>${richPair(t.descriptionEn,t.descriptionZh)}</p>`;
const heading=t=>`<div class="daily-math-kicker"><a href="/math/">${pair('Daily mathematics','每日数学')}</a>${dateStamp(t)}</div>`;
const source=t=>`<a class="daily-math-source" data-math-source href="${e(t.source.url)}">${pair(t.source.en,t.source.zh)}</a>`;
const formula=t=>`<div class="daily-math-formula" data-math-formula><div data-math-expression="${t.id}" data-latex="${e(t.formula)}"${t.compactFormula?' data-compact-formula':''}>
     <div class="daily-math-full">${renderDisplayMath(t.formula)}</div>
     ${t.compactFormula?`<div class="daily-math-compact">${renderDisplayMath(t.compactFormula)}</div>`:''}
    </div></div>`;
export const emptyMathNote=()=>`<div class="daily-math-identity"><h2 id="daily-math-title">${pair('Mathematics archive','数学往期')}</h2><a class="daily-math-source" href="/math/">${pair('Browse the collection','浏览往期内容')}</a></div>`;
export function mathNote(t){
 if(!t)return emptyMathNote();
 return `<div class="daily-math-identity">
  <div class="daily-math-kicker"><span>${pair('THE MATHEMATICS','背后的数学')}</span><a href="/math/${t.date}/">${dateStamp(t)}</a></div>
  <h2 id="daily-math-title" data-math-title>${pair(t.en,t.zh)}</h2>
  ${formula(t)}
 </div>
 <div class="daily-math-explanation">
  <div data-math-copy="${t.id}">
   ${description(t)}
   <p class="daily-math-reading" data-math-reading>${richPair(t.readingEn,t.readingZh)}</p>
  </div>
  ${furtherReading(t)}
  <div class="daily-math-links">
   ${source(t)}
   <a class="daily-math-source" href="/math/">${pair('Archive','往期')}</a>
   <a class="daily-math-source" href="/math/${t.date}/">${pair('Permalink','日期链接')}</a>
  </div>
 </div>`;
}
export function mathInitial(t,date){return `<script type="application/json" data-math-entry>${JSON.stringify(t?{date:t.date,id:t.id,renderer:t.renderer}:{date}).replaceAll('<','\\u003c')}</script>`;}
export function mathPage(t){
 return `<main id="main" class="site-width">
  <article class="math-entry-stage" data-daily-math data-math-fixed-date="${t.date}" aria-labelledby="daily-math-title">
   <header>
    ${heading(t)}
    <h1 id="daily-math-title" data-math-title>${pair(t.en,t.zh)}</h1>
   </header>
   <figure class="math-construction">
    <div class="math-diagram">${diagram(t)}<canvas id="surface-canvas" aria-hidden="true" hidden></canvas></div>
    <div class="math-controls" hidden>
     <button type="button" aria-controls="surface-canvas" data-math-toggle>
      <span data-pause>${pair('Pause','暂停')}</span><span data-play hidden>${pair('Play','播放')}</span>
     </button>
     <label>${pair('Animation','动画进度')}<input type="range" min="0" max="1000" step="1" aria-controls="surface-canvas"></label>
    </div>
    <figcaption data-math-reading>${richPair(t.readingEn,t.readingZh)}</figcaption>
   </figure>
   <div class="daily-math-explanation" data-math-copy="${t.id}">
    ${description(t)}
    ${formula(t)}
    ${source(t)}
    ${furtherReading(t)}
   </div>
   ${mathInitial(t,t.date)}
  </article>
  ${signature()}
 </main>`;
}
export function mathArchive(entries,today,year){
 const years=[...new Set(entries.map(t=>t.date.slice(0,4)))].sort().reverse();
 const rows=year?entries.filter(t=>t.date.startsWith(year)):entries;
 // Year pages stay bounded to at most 366 rows. The landing page carries only recent
 // history plus this year's prepared queue; older entries remain on their year page.
 const listed=year?rows:[...rows.filter(t=>t.date<=today).slice(-30),...rows.filter(t=>t.date>today).slice(0,31)];
 return `<main id="main" class="site-width math-archive" data-math-archive${year?' data-year-archive':''}><header class="math-index-lead"><div><a href="/about/">${pair('Dapeng Feng','冯大鹏')}</a><h1>${pair(year?`Mathematics · ${year}`:'Daily mathematics',year?`${year} 年每日数学`:'每日数学')}</h1><p>${pair('Open a date to explore a diagram. Pause it, move the slider and compare two positions.','选一天，打开图解。把动画停在两个不同的位置，看看哪些量跟着变，哪些始终不变。')}</p></div>${plate(artwork('daily-math'),{eager:true})}</header><nav class="math-years" aria-label="Years / 年份"><a href="/math/">${pair('Recent','最近')}</a>${years.map(y=>`<a data-math-year="${y}" href="/math/${y}/"${y>today.slice(0,4)?' hidden':''}>${y}</a>`).join('')}</nav><ol class="math-archive-list">${[...listed].reverse().map(t=>`<li data-entry-date="${t.date}"${t.date>today?' hidden':''}><a href="/math/${t.date}/"><time datetime="${t.date}">${t.date}</time><span>${pair(t.en,t.zh)}</span></a></li>`).join('')}</ol><p data-math-archive-empty${listed.some(t=>t.date<=today)?' hidden':''}>${pair('No entries published yet.','暂时没有已发布内容。')}</p></main>`;
}
export function mathMetadata(t){return [t.en,t.zh,t.descriptionEn.replace(/\\\(|\\\)/g,''),t.descriptionZh.replace(/\\\(|\\\)/g,'')];}
