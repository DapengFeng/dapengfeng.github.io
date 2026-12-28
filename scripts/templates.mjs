import {readFileSync} from 'node:fs';
const layoutTemplate = readFileSync(new URL('../src/templates/layout.html', import.meta.url), 'utf8');
import {pair} from './i18n.mjs';
import {editorial,curatedRelated,seriesGuide} from './editorial-views.mjs';
import {mathNote,mathInitial} from './daily-math-views.mjs';
import {discussions} from './discussions.mjs';
import {shareTrigger,articleSharing} from './sharing.mjs';
import {loadSupport,supportTrigger,supportDialog} from './support.mjs';
import {collectSeries,seriesMetadata,renderSeriesPreviews} from './series.mjs';
import { categories, site, escape as e } from './config.mjs';
import {identity,selectedWork,aboutPage,profileStyles,channels} from './profile.mjs';
import {articleImage,artwork,plate} from './illustrations.mjs';
import {signature} from './signature.mjs';
import {readingScript} from './reading-config.mjs';
const readingLinks = JSON.parse(readFileSync(new URL('../content/reading-links.json', import.meta.url), 'utf8'));

function readingPlate(post) {
 const src=articleImage(post);
 if(!src)return '';
 const picture=plate(src,{eager:true});
 const link=readingLinks[post.slug];
 if(!link)return `<div class="essay-plate">${picture}</div>`;
 if(!post.headings.some(item=>item.id===link.anchor))throw Error('Unknown reading link for '+post.slug+'#'+link.anchor);
 return `<a class="essay-plate" href="#${e(link.anchor)}">${picture}<span>${pair(link.en,link.zh)}</span></a>`;
}

export function art(type, id = '') {
 const key = `g-${type}-${id}`;
 let shapes = '';
 if (type === 'spike') {
   for(let i=0;i<5;i++) {const y=45+i*27; let d=`M0 ${y}`; for(let x=0;x<600;x+=3){let phase=(x+25*i)%96; let v=phase>73&&phase<85?Math.sin((phase-73)/12*Math.PI)*25:Math.sin(x*.022+i)*3; d+=` L${x} ${y-v}`;} shapes+=`<path d="${d}" fill="none" stroke="${i===2?'#c5fb7c':'#658960'}" stroke-width="${i===2?2:1}" opacity="${i===2?1:.5}"/>`;}
   shapes+='<circle cx="313" cy="77" r="4" fill="#d8ff9e"/><circle cx="313" cy="77" r="11" fill="#bcf46e22"/>';
 } else if(type === 'vision') {
   shapes='<path d="M155 100Q300 -15 445 100Q300 215 155 100Z" fill="#202b27" stroke="#efb2bd" stroke-width="2"/><circle cx="300" cy="100" r="54" fill="#345142" stroke="#b9eaa4" stroke-width="2"/><circle cx="300" cy="100" r="24" fill="#0f1912"/><path d="M50 75H154M50 100H180M50 125H154M445 100L485 65H550M445 100L500 100H565M445 100L485 135H550" fill="none" stroke="#c0f47b" stroke-width="2"/><circle cx="320" cy="80" r="8" fill="#deefe2"/>';
 } else if(type === 'rust') {
   shapes='<circle cx="205" cy="100" r="51" fill="none" stroke="#bb96ef" stroke-width="1"/><circle cx="205" cy="100" r="59" fill="none" stroke="#bb96ef" stroke-width="1" stroke-dasharray="3 7"/><text x="205" y="113" text-anchor="middle" fill="#d1b4f5" font-size="41" font-weight="700" font-family="monospace">R</text><path d="M366 47 412 73 412 126 366 153 320 126 320 73Z" fill="none" stroke="#8ca6f1"/><text x="366" y="111" fill="#a7bffe" text-anchor="middle" font-size="29" font-family="monospace">C++</text><path d="M270 100H302M296 95l6 5-6 5" fill="none" stroke="#708072"/><text x="286" y="125" fill="#78817a" font-size="10" text-anchor="middle" font-family="monospace">vs.</text>';
 } else if(type === 'gpu'||type === 'matrix'||type==='systems') {
   for(let y=0;y<5;y++)for(let x=0;x<12;x++){let active=type==='matrix'?Math.abs(x-y-3)<2:(x+y)%4!==0;shapes+=`<rect x="${100+x*32}" y="${29+y*30}" width="24" height="22" rx="3" fill="${active?'#284845':'#161f22'}" stroke="${active?'#508580':'#263432'}"/><path d="M${107+x*32} ${37+y*30}h10" stroke="${active?'#8cbeb5':'#344b49'}"/>`;}
 } else if(type==='benchmark') {
   for(let i=0;i<9;i++)shapes+=`<rect x="${105+i*43}" y="${160-[38,70,53,103,86,121,99,135,124][i]}" width="23" height="${[38,70,53,103,86,121,99,135,124][i]}" rx="2" fill="${i===7?'#e9b77c':'#604d39'}"/><path d="M${116+i*43} ${153-[38,70,53,103,86,121,99,135,124][i]}v14" stroke="#e9b77c"/>`;
 } else if(type==='wave'||type==='physics') {
   for(let k=0;k<3;k++){let d='';for(let x=0;x<=600;x+=3)d+=`${x?'L':'M'}${x} ${100+Math.sin(x*.027+k*.8)*(45-k*8)}`;shapes+=`<path d="${d}" stroke="${['#8dbbf8','#456382','#304557'][k]}" fill="none" stroke-width="${k?1:2}"/>`;}
 } else {
   for(let i=0;i<6;i++)shapes+=`<ellipse cx="300" cy="105" rx="${35+i*27}" ry="${13+i*11}" fill="none" stroke="#677b4d" transform="rotate(-20 300 105)" opacity="${1-i*.1}"/>`;
   shapes+='<path d="M390 65 361 91 329 97 311 108 300 105" fill="none" stroke="#c4f77a" stroke-width="2"/><circle cx="300" cy="105" r="4" fill="#c4f77a"/>';
 }
 return `<svg class="card-art" viewBox="0 0 600 200" aria-hidden="true"><defs><pattern id="${key}" width="24" height="24" patternUnits="userSpaceOnUse"><path d="M24 0H0V24" fill="none" stroke="#a8bfac" stroke-opacity=".07" stroke-width=".6"/></pattern></defs><rect width="600" height="200" fill="url(#${key})"/>${shapes}</svg>`;
}
export function header(active='') {
 return `<a class="site-skip" href="#main">跳到主要内容</a><header class="lab-header"><div class="site-width header-row"><a class="lab-brand" href="/" aria-label="冯大鹏的知识实验室首页"><img width="36" height="36" src="/assets/favicon.svg" alt=""><span class="brand-name">Dapeng Feng</span></a><nav class="desktop-nav" aria-label="主导航">${[['/','首页','home'],['/publications/','论文','publications'],['/blog/','知识库','blog'],['/categories/','分类','categories'],['/archive/','时间线','archive'],['/about/','关于','about']].map(([href,title,id])=>`<a href="${href}" ${active===id?'aria-current="page"':''}>${title}</a>`).join('')}</nav><button class="search-trigger" aria-label="搜索知识库"><svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><circle cx="10.5" cy="10.5" r="6.5"/><path d="m16 16 5 5"/></svg><span>搜索知识</span><kbd>⌘ K</kbd></button><a class="github-link" href="${site.github}" target="_blank" rel="noopener noreferrer" aria-label="GitHub（新窗口）"><svg viewBox="0 0 24 24" fill="currentColor" aria-hidden="true"><path d="M12 2a10 10 0 0 0-3.16 19.49c.5.09.68-.22.68-.48v-1.86c-2.78.61-3.37-1.18-3.37-1.18-.45-1.16-1.11-1.47-1.11-1.47-.91-.62.07-.61.07-.61 1 .07 1.53 1.03 1.53 1.03.89 1.53 2.34 1.09 2.91.83.09-.65.35-1.09.64-1.34-2.22-.25-4.56-1.11-4.56-4.94 0-1.09.39-1.99 1.03-2.69-.1-.25-.45-1.27.1-2.65 0 0 .84-.27 2.75 1.03A9.6 9.6 0 0 1 12 6.82c.85 0 1.7.11 2.5.34 1.91-1.3 2.75-1.03 2.75-1.03.55 1.38.2 2.4.1 2.65.64.7 1.03 1.6 1.03 2.69 0 3.84-2.34 4.69-4.57 4.94.36.31.68.92.68 1.85v2.75c0 .27.18.58.69.48A10 10 0 0 0 12 2Z"/></svg></a><button class="mobile-menu" aria-label="展开导航" aria-expanded="false">☰</button></div></header>`;
}
export function footer() { return `<footer class="lab-footer site-width"><div><a class="footer-name" href="/"><img width="30" height="30" alt="" src="/assets/favicon.svg">${pair(site.author,site.authorZh)}</a><p>${pair(editorial.mission.title.en,editorial.mission.title.zh)}</p></div><div class="footer-links"><a href="/archive/">文章归档</a><a href="/feed.xml">RSS</a><a href="/about/#follow">${pair('Contact','联系我')}</a><span>© ${new Date().getFullYear()} ${pair(site.author,site.authorZh)}</span></div></footer>`; }
export function shell({title, description=site.description, body, active='', url='/', extraHead='', extraScripts=''}) {
 const token=process.env.CLOUDFLARE_WEB_ANALYTICS_TOKEN?.trim();
 if(token&&!/^[a-f0-9]{32}$/i.test(token))throw Error('CLOUDFLARE_WEB_ANALYTICS_TOKEN must be the 32-character token from the Cloudflare Web Analytics snippet, not a variable name or the full snippet.');
 const standard=token&&url!=='/404.html'?`<script type="module" src="/assets/analytics.js" data-analytics-token="${e(token)}" data-analytics-host="${e(new URL(site.url).hostname)}"></script>`:'';
 const analytics=standard+readingScript(url);
 const values={TITLE:e(title),DESCRIPTION:e(description),CANONICAL:site.url+url,TYPE:url.endsWith('.html')?'article':'website',SITE_URL:site.url,EXTRA_HEAD:extraHead,HEADER:header(active),BODY:body,FOOTER:footer(),EXTRA_SCRIPTS:extraScripts,ANALYTICS:analytics};
 return layoutTemplate.replace(/\{\{([A-Z_]+)\}\}/g,(_,key)=>values[key]??'');
}
export function dateMeta(p) {
 const en=p.minutesEn??p.minutes,zh=p.minutesZh??p.minutes,both=p.minutesBoth??p.minutes;
 return `<span>${p.dateKind==='added'?'收录':'发布'} <time datetime="${p.date}">${p.date.replaceAll('-','.')}</time></span><span data-reading-minutes data-minutes-en="${en}" data-minutes-zh="${zh}" data-minutes-both="${both}">${pair(`${both} min read`,`${both} 分钟阅读`)}</span>`;
}
export function card(p, featured=false) {
 const c=categories.find(c=>c.id===p.category);
 return `<article class="knowledge-card ${featured?'featured-card':''}" data-category="${p.category}" data-date="${p.date}" data-title="${e(p.title)}" data-title-en="${e(p.titleEn||p.title)}" data-title-zh="${e(p.title)}" data-search="${e([p.title,p.titleEn,p.description,p.descriptionEn,p.cardDescription,p.cardDescriptionEn,...p.tags].join(' ').toLowerCase())}">
  <a class="card-link" href="${p.url}">
   <div class="card-visual">${articleImage(p)?plate(articleImage(p)):art(p.art,p.slug+(featured?'-featured':''))}</div>
   <div class="card-copy">
    <div class="card-category" style="--category-color:${c.color}"><i></i>${pair(c.en,c.name)}</div>
    <h3>${pair(p.titleEn||p.title,p.title)}</h3>
    <p>${pair(p.cardDescriptionEn||p.descriptionEn||p.description,p.cardDescription||p.description)}</p>
    ${p.readingReason?`<p class="card-connection">${pair(p.readingReason.en,p.readingReason.zh)}</p>`:''}
    <div class="card-meta">${dateMeta(p)}</div>
   </div>
  </a>
 </article>`;
}
function fieldHeading(titleEn,title,details,aside='') {
 return `<header class="field-heading"><div>
    <h1>${pair(titleEn,title)}</h1>
    <p>${details}</p></div>${aside}</header>`;
}
export function categoryCards(posts) {
 const examples={math:'optimizers-05-matrix-geometry',physics:'icecube-neutrinos-nobel-2026',
  systems:'pytorch-02-tensor-strides-storage',benchmark:'benchmark-with-evidence',
  biology:'human-memory-systems',finance:'financial-statements-01-three-statements',travel:'chaoshan-streets-and-sea'};
 return `<nav class="topic-shelf" aria-label="Topics / 分类">${categories.map(c=>{
   const entries=posts.filter(p=>p.category===c.id&&!p.archiveOnly);
   const example=entries.find(p=>p.slug===examples[c.id])||entries[0];
   return `<a href="#${c.id}">${example?plate(articleImage(example)):''}<strong>${pair(c.en,c.name)}</strong><span>${String(entries.length).padStart(2,'0')}</span></a>`;
 }).join('')}</nav>`;
}
export function filters(posts) {return `<div class="library-controls"><div class="filter-tabs" role="group" aria-label="按知识分类筛选"><button class="active" data-category-filter="all" aria-pressed="true">全部 <span>${posts.length}</span></button>${categories.map(c=>`<button data-category-filter="${c.id}" aria-pressed="false">${c.name}</button>`).join('')}</div><label class="sort-label"><span class="sr-only">文章排序</span><select id="article-sort"><option value="newest">最新发布</option><option value="oldest">最早发布</option><option value="title">标题 A–Z</option></select></label></div>`;}
export function home(posts,scene,date) {
 const visible=posts.filter(p=>!p.archiveOnly);
 const latest=visible.slice(0,4);
 const series=collectSeries(posts).find(group=>group.id==='pytorch-internals');
 const routes=[
  {url:series?.url||'/blog/?category=systems',en:'Inside PyTorch',zh:'沿着 PyTorch 深入',descriptionEn:'From tensor storage to dispatch, gradients and compiled kernels.',description:'从张量存储到算子调度、梯度与编译内核。'},
  {url:'/math/',en:'One mathematical idea',zh:'每天理解一个数学想法',descriptionEn:'A drawing, a relation, and the principle that connects them.',description:'从一幅图、一个关系式，读懂它们背后的原理。'},
  {url:'/series/reading-financial-statements/',en:'Read a business through its accounts',zh:'和巴菲特、芒格一起读财报',descriptionEn:'Connect cash, business quality and price through real disclosures and worked examples.',description:'用真实披露与算例，把现金、生意质量和买入价格连起来。'},
  {url:'/blog/?category=travel',en:'Places & observations',zh:'在路上的观察',descriptionEn:'Places, everyday life, and moments worth keeping in words and photographs.',description:'用照片与文字，留下一个地方的风景、日常与片刻。'}
 ];
 return shell({title:site.author,active:'home',body:`
 <main id="main" class="home-editorial">
  <section class="home-math-stage" data-daily-math aria-labelledby="home-title">
   <div class="home-hero site-width">
    ${identity()}
   </div>
   <div class="daily-math-background"><canvas id="surface-canvas" aria-hidden="true"></canvas><aside class="daily-math-note site-width" aria-labelledby="daily-math-title">${mathNote(scene)}</aside></div>${mathInitial(scene,date)}
  </section>
  ${selectedWork()}
  <section class="site-width category-section home-routes" aria-labelledby="explore-title">
   <div class="section-heading"><h2 id="explore-title">${pair('Follow a thread','沿着一个问题深入')}</h2><a class="quiet-link" href="/categories/">${pair('All topics','全部分类')}</a></div>
   <nav class="reading-routes" aria-label="Reading paths / 阅读路径">${routes.map((route,i)=>`<a href="${route.url}">${plate([artwork('series-pytorch-internals'),artwork('daily-math'),artwork('series-reading-financial-statements'),'/assets/content/chaoshan/sea-through-trees-640.webp'][i])}<h3>${pair(route.en,route.zh)}</h3><p>${pair(route.descriptionEn,route.description)}</p></a>`).join('')}</nav>
  </section>
  <section class="site-width recent-section" id="recent" aria-labelledby="recent-title">
   <div class="section-heading"><h2 id="recent-title">${pair('Recent notes','最近更新')}</h2><a class="quiet-link" href="/archive/">${pair('Timeline','时间线')}</a></div>
   <div class="recent-notes">${latest.map(p=>`<a href="${p.url}"><time datetime="${p.date}">${p.date.replaceAll('-','.')}</time><div><h3>${pair(p.titleEn,p.title)}</h3><p>${pair(p.cardDescriptionEn||p.descriptionEn,p.cardDescription||p.description)}</p></div>${plate(articleImage(p))}</a>`).join('')}</div>
  </section>
  ${channels()}
 </main>`,extraHead:'<link rel="stylesheet" href="/assets/math.css"><link rel="stylesheet" href="/assets/daily-math.css">'+profileStyles,extraScripts:'<script type="module" src="/assets/surface.js"></script>'});
}
export function library(posts) {
 const visible=posts.filter(p=>!p.archiveOnly);
 const search=`<label class="inline-search"><svg width="22" height="22" viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.6"><circle cx="10.5" cy="10.5" r="6.5"/><path d="m16 16 5 5"/></svg><input type="search" id="library-search" placeholder="筛选标题、摘要与标签…" aria-label="筛选知识库"></label>`;
 const count=collectSeries(posts).length;
 return shell({title:'知识库',url:'/blog/',active:'blog',body:`
  <main id="main" class="site-width notebook">
   ${fieldHeading('Notebook','笔记',pair(`${visible.length} essays · ${count} series`,`${visible.length} 篇文章 · ${count} 个专题`),search)}
   ${seriesLinks(posts)}
   <section class="notebook-collection" aria-labelledby="all-notes">
    <div class="collection-bar">
      <h2 id="all-notes">${pair('Essays','文章')}</h2>
      <div id="result-count" aria-live="polite">共 ${visible.length} 篇笔记</div>
      <div class="view-choice" hidden role="group" aria-label="Layout / 排版">
        <button type="button" data-view="gallery" aria-pressed="true" aria-label="Gallery / 图文"><svg viewBox="0 0 20 20" aria-hidden="true"><path d="M2 2h6v6H2zM12 2h6v6h-6zM2 12h6v6H2zM12 12h6v6h-6z"/></svg></button>
        <button type="button" data-view="list" aria-pressed="false" aria-label="List / 列表"><svg viewBox="0 0 20 20" aria-hidden="true"><path d="M1 4h3m3 0h12M1 10h3m3 0h12M1 16h3m3 0h12"/></svg></button>
      </div>
    </div>
    ${filters(visible)}
    <div class="article-grid" data-library>${visible.map(p=>card(p)).join('')}</div>
    <div class="empty-state" hidden><h3>没有找到匹配的笔记</h3><p>试试其他关键词，或换一个探索方向。</p><button data-reset-filters>清除筛选</button></div>
    <div class="library-footer"><a href="/archive/">完整归档</a></div>
   </section>
  </main>`});
}
export function categoryPage(posts) {
 return shell({title:'知识分类',url:'/categories/',active:'categories',body:`
  <main id="main" class="site-width topics-page">
   ${fieldHeading('Topics','按主题阅读',pair('From a line of code to a landscape, each question has its own scale.','小到一行代码，大到一片山海。我想弄明白的事，都记在这里。'))}
   ${categoryCards(posts)}
   ${categories.map(c=>`<section class="category-group" id="${c.id}">
     <div class="section-heading"><h2>${pair(c.en,c.name)}</h2><a href="/blog/?category=${c.id}">浏览分类</a></div>
     ${posts.filter(p=>p.category===c.id&&!p.archiveOnly).map(p=>`<a class="index-row" href="${p.url}"><time>${p.date}</time><h3>${pair(p.titleEn,p.title)}</h3><span>${p.tags.slice(0,3).map(e).join(' · ')}</span></a>`).join('')}
   </section>`).join('')}
  </main>`});
}
export function archive(posts) {
 const years=[...new Set(posts.map(p=>p.date.slice(0,4)))];
 return shell({title:'时间线',url:'/archive/',active:'archive',body:`
  <main id="main" class="site-width notes-timeline">
   ${fieldHeading('Chronology','写作时间线',pair(`${posts.length} entries, most recent first`,`共 ${posts.length} 篇，按首次发表时间倒序排列`),`<nav aria-label="Years / 年份">${years.map(y=>`<a href="#y-${y}">${y}</a>`).join('')}</nav>`)}
   ${years.map(year=>{
      const entries=posts.filter(p=>p.date.startsWith(year));
      return `<section class="timeline-year" id="y-${year}"><h2>${year}</h2><div>${entries.map(p=>`
        <a class="timeline-entry" href="${p.url}"><time datetime="${p.date}">${p.date.slice(5).replace('-','.')}${p.dateKind==='added'?'<small>收录</small>':''}</time>
        <div><span class="timeline-category">${categories.find(c=>c.id===p.category).name}${p.archiveOnly?' / 早期记录':''}</span>
          <h3>${pair(p.titleEn,p.title)}</h3></div>${plate(articleImage(p))}</a>`).join('')}</div></section>`;
   }).join('')}
  </main>`});
}
export function about() {
 return shell({title:site.author,url:'/about/',active:'about',extraHead:profileStyles,body:aboutPage()});
}
// Keep the native section titles intact and number the contents only once.
const sectionName = value => value.replace(/^\s*\d+[.、．)](?!\d)\s*/u,'');
export function article(p, posts, related = []) {
 const support=loadSupport();
 const c=categories.find(c=>c.id===p.category);
 const toc=p.headings.filter(h=>h.level===2);
 const shortLead=p.cardDescription && p.cardDescriptionEn && !['travel','biology'].includes(p.category);
 const lead=shortLead ? pair(p.cardDescriptionEn,p.cardDescription) : pair(p.descriptionEn,p.description);
 related=curatedRelated(p,posts,related);
 return shell({title:p.title,description:p.description,url:p.url,active:'blog',extraHead:`<link rel="stylesheet" href="/assets/math.css">${p.styles?`<style>${p.styles}</style><link rel="stylesheet" href="/assets/legacy.css">`:''}<link rel="stylesheet" href="/assets/reader.css"><link rel="stylesheet" href="/assets/discussions.css"><link rel="stylesheet" href="/assets/sharing.css"><link rel="stylesheet" href="/assets/support.css"><link rel="stylesheet" href="/assets/attention.css">`,body:`<div class="article-progress" aria-hidden="true"></div><main id="main" data-subject="${c.id}" class="site-width article-page article-${p.category==='travel'?'travel':'technical'}"><div class="breadcrumbs"><a href="/blog/">知识库</a><span>/</span><a href="/blog/?category=${c.id}">${c.name}</a></div>
 <header class="article-heading illustrated-lead">
  ${readingPlate(p)}
  <h1>${e(p.title)}</h1><p>${lead}</p><div class="article-byline"><img alt="" class="byline-seal" src="/assets/favicon.svg" width="26" height="26"><a class="article-author" rel="author" href="/about/">${pair(site.author,site.authorZh)}</a><i></i>${dateMeta(p)}${p.updated?`<span>更新 <time datetime="${p.updated}">${p.updated}</time></span>`:''}</div>${p.dateKind==='added'?'<p class="date-note">原文未标注发布日期；以上为本站收录日期。</p>':''}</header>${seriesNavigation(p,posts)}<div class="reading-layout"><aside class="article-toc"><details open><summary>本篇目录</summary><nav aria-label="文章目录">${toc.map((h,i)=>`<a href="#${e(h.id)}" ${h.titleEn?'':`data-lang="${h.lang||'en'}"`}><span aria-hidden="true">${String(toc.slice(0,i+1).filter(x=>x.lang===h.lang).length).padStart(2,'0')}</span>${h.titleEn?pair(sectionName(h.titleEn),sectionName(h.titleZh)):e(sectionName(h.title))}</a>`).join('')||'<span class="muted">短篇笔记</span>'}</nav></details><div class="toc-bottom"><span id="read-percentage">READING · 0%</span><a href="#main">回到顶部</a></div></aside><div class="article-reading-main"><article class="article-body " id="article-content">${renderSeriesPreviews(p,posts)}</article><div class="article-tags">${p.tags.map(t=>`<a href="/blog/?q=${encodeURIComponent(t)}"># ${e(t)}</a>`).join('')}</div>${signature()}${articleSharing(p)}${supportDialog(support)}</div></div>${seriesDirectory(p,posts)}${related.length?`<section class="related-section"><div class="section-heading"><h2>${pair('Read next','接着读')}</h2><a href="/blog/">返回知识库</a></div><div class="featured-grid">${related.map(x=>card(x)).join('')}</div></section>`:''}${discussions(p,shareTrigger()+(support.paypal.url?supportTrigger():''))}</main>`,extraScripts:`<script src="/assets/sharing.js" defer></script><script src="/assets/support.js" defer></script><script src="/assets/discussions.js" defer></script><script src="/assets/article.js" defer></script><script src="/assets/attention.js" defer></script>${p.hasCode?'<script src="/assets/syntax.js" defer></script>':''}${p.lab?'<script src="/assets/labs.js" defer></script>':''}${p.isPaired?'<script src="/assets/paired.js" defer></script>':''}${p.hasCompiler?'<script src="/assets/compiler.js" defer></script>':''}${p.hasCode?'<script src="/assets/code-copy.js" defer></script>':''}${p.hasReadingDemos?'<script type="module" src="/assets/reading-demos.js"></script>':''}`});
}

const shortTitles = {
 'optimizer-methods':['Optimizer mathematics','优化器的数学原理'],
 'reading-financial-statements':['Reading financial statements','读懂公司财报'],
 'roadster-engineering':['Roadster engineering','Roadster 工程学'],
 'pytorch-internals':['Inside PyTorch','PyTorch 源码之旅'],
};
export function seriesLinks(posts) {
 const groups=collectSeries(posts);if(!groups.length)return '';
 return `<nav class="series-links" aria-label="Learning series / 学习专题">${groups.map(g=>`<a href="${g.url}">
    ${plate(artwork('series-'+g.id))}
    <strong>${pair(...(shortTitles[g.id]||[g.titleEn,g.title]))}</strong>
    <span>${pair(`${g.posts.length} essays`, `共 ${g.posts.length} 期`)}</span>
  </a>`).join('')}</nav>`;
}
export function seriesPage(group){
 const [titleEn,title,descriptionEn,description]=seriesMetadata(group);
 const published=new Set(group.posts.map(post=>post.series.part));
 const upcoming=[...(group.roadmap?.values()||[])].filter(entry=>!published.has(entry.part)).sort((a,b)=>a.part-b.part);
 const roadmap=upcoming.length?`<section class="series-upcoming" aria-labelledby="series-upcoming-title"><h2 id="series-upcoming-title">${pair('Planned installments','后续规划')}</h2><ol class="series-roadmap">${upcoming.map(entry=>`<li value="${entry.part}" data-series-part="${entry.part}"><span class="series-upcoming-part">${pair(`Part ${entry.part}`,`第 ${entry.part} 期`)}</span><div><h3>${pair(entry.titleEn,entry.title)}</h3>${entry.descriptionEn?`<p>${pair(entry.descriptionEn,entry.description)}</p>`:''}</div></li>`).join('')}</ol></section>`:'';
 return shell({title,url:group.url,active:'blog',body:`<main id="main" class="site-width journal-series">
   <header class="series-intro">
     <div><a class="series-origin" href="/blog/">${pair('Notebook','知识库')}</a>
       <h1>${pair(titleEn,title)}</h1><p>${pair(descriptionEn,description)}</p>
       <a class="first-essay" href="${group.posts[0].url}">${pair('Read the first essay','从第一篇读起')}</a>
     </div>
     ${plate(artwork('series-'+group.id),{eager:true})}
   </header>
   ${seriesGuide(group)}
   <ol class="series-episodes">${group.posts.map(p=>`<li id="part-${p.series.part}" value="${p.series.part}">
     <a href="${p.url}">${plate(articleImage(p))}<div><span class="series-label">${pair(`Part ${String(p.series.part).padStart(2,'0')}`,`第 ${p.series.part} 期`)} · <time datetime="${p.date}">${p.date}</time></span>
     <h2>${pair(p.titleEn,p.title)}</h2><p>${pair(p.descriptionEn,p.description)}</p></div></a>
   </li>`).join('')}</ol>
   ${roadmap}${signature()}
  </main>`});
}
export function seriesNavigation(post,posts){
 if(!post.series)return '';
 const group=collectSeries(posts).find(g=>g.id===post.series.id),index=group.posts.findIndex(p=>p.slug===post.slug),previous=group.posts[index-1],next=group.posts[index+1];
 return `<div class="series-navigation"><nav class="article-series" aria-label="Series navigation / 专题导航"><a href="${group.url}">${pair(group.titleEn,group.title)}</a><span>${pair(`Part ${post.series.part}`,`第 ${post.series.part} 期`)}</span><div>${previous?`<a rel="prev" href="${previous.url}">${pair('Previous part','上一期')}</a>`:''}${next?`<a rel="next" href="${next.url}">${pair('Next part','下一期')}</a>`:''}</div></nav></div>`;
}

export function seriesDirectory(post,posts){
 if(!post.series)return '';
 return `<div class="series-footer"><details class="series-directory" open><summary>${pair('Series contents','专题目录')}</summary>${renderSeriesPreviews({...post,html:'<div data-series-preview></div>'},posts)}</details></div>`;
}
