import {readFileSync, readdirSync} from 'node:fs';
import {site, escape as e} from './config.mjs';
import {pair} from './i18n.mjs';
import {drawPaper,marker} from './publication-figures.mjs';
import {signature} from './signature.mjs';

const topics = {
  perception: {label:['Perception','三维感知'], question:['Where is the object in 3D?','照片里的物体，离我们有多远？'], at:[23,43], color:'#ffcd87'},
  slam: {label:['SLAM','定位与建图'], question:['How do you map a place while moving?','一边走，一边怎样把地图画准？'], at:[35,71], color:'#c0f47b'},
  datasets: {label:['Datasets','数据集'], question:['Which measurements can we compare?','不同的定位方法，怎样公平比较？'], at:[76,59], color:'#79e5c7'},
  exploration: {label:['Exploration','主动探索'], question:['Which frontier should the robot visit?','下一步去哪里，还要走多远？'], at:[70,25], color:'#94d2ff'},
};
const types = {journal:['Journal','期刊'], conference:['Conference','会议']};
const data = file => JSON.parse(readFileSync('content/'+file,'utf8'));
const notes = Object.assign({}, ...readdirSync('content/publication-notes')
  .filter(file=>file.endsWith('.json')).map(file=>data('publication-notes/'+file)));
export const papers = data('publications.json').sort((a,b)=>b.year-a.year);
const comparisons = data('publication-comparisons.json');
const paperUrl = p => `/publications/${p.id}/`;
const doiUrl = p => 'https://doi.org/'+p.doi;
const number = i => String(i+1).padStart(2,'0');

function bibtex(p) {
  const journal = p.type==='journal';
  const fields = {
    title:'{'+p.title+'}',
    author:p.authors.map(a=>a==='Luc Van Gool'?'Van Gool, Luc':a).join(' and '),
    [journal?'journal':'booktitle']:p.venue,
    year:p.year, volume:p.volume, number:p.issue, pages:p.pages?.replace('-','--'),
    note:p.earlyAccess?'Early Access':undefined, doi:p.doi,
  };
  const values = Object.entries(fields).filter(([,v])=>v).map(([k,v])=>`  ${k} = {${v}}`);
  return `@${journal?'article':'inproceedings'}{${p.id}-${p.year},\n${values.join(',\n')}\n}`;
}
export function bibliography() {
  return papers.map(bibtex).join('\n\n')+'\n';
}
function citation(p) {
  return `<details class="pub-citation"><summary>BibTeX</summary>
    <div><button type="button" hidden data-copy-bib>${pair('Copy','复制')}</button>
    <span role="status"></span><pre tabindex="0" lang="en">${e(bibtex(p))}</pre></div>
  </details>`;
}
function byline(p) {
  return `<p class="pub-byline" lang="en">${p.authors.map(name=>name===site.author?`<strong>${e(name)}</strong>`:e(name)).join(', ')}</p>`;
}
function reference(p) {
  const issue = p.volume ? ` ${p.volume}(${p.issue})` : '';
  const pages = p.pages ? ', '+p.pages.replace('-','–') : '';
  return `<p class="pub-reference"><cite lang="en">${e(p.venue)}</cite>${issue}${pages}${p.earlyAccess?' · Early Access':''}
    ${p.onlineYear?` · ${pair('Online '+p.onlineYear,p.onlineYear+' 年在线首发')}`:''}</p>`;
}
function resources(p,full=false) {
  return `<div class="pub-resources">
    ${full?'':`<a class="pub-test-link" href="${paperUrl(p)}#experiment">${pair('Proposed test','验证方案')}</a>`}
    <a href="${doiUrl(p)}">${full?'DOI '+e(p.doi):'DOI'}</a>
    ${p.project?`<a href="${e(p.project)}">${pair('Project','项目主页')}</a>`:''}
    ${p.repository?`<a href="${e(p.repository)}">GitHub</a>`:''}
    ${citation(p)}
  </div>`;
}
function scholar() {
  return `<a class="pub-scholar" href="${e(site.scholar)}"><svg viewBox="0 0 24 24" width="21" height="21" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linejoin="round"><path d="m2 9 10-5 10 5-10 5zM6 11v6q6 5 12 0v-6m3-1v7"/></svg>Google Scholar</a>`;
}
function researchMap() {
  const entries=Object.entries(topics);
  const fallback=key=>paperUrl(papers.find(p=>p.topic===key));
  return `<figure class="pub-map">
    <div class="pub-landscape">
      <img src="/assets/content/publications/lidar-town.webp" width="1536" height="1024" alt="" fetchpriority="high">
      <div class="pub-shade"></div>
      ${entries.map(([key,t])=>`<aside class="pub-tooltip" hidden data-preview="${key}" style="--tone:${t.color}" aria-hidden="true">
        ${pair(...t.question)}<span lang="en">${papers.filter(p=>p.topic===key).map(p=>e(p.name)).join(' · ')}</span>
      </aside>`).join('')}
      ${entries.map(([key,{label,at,color}],i)=>`<a href="${fallback(key)}" class="pub-pin" data-region="${key}" style="--x:${at[0]}%;--y:${at[1]}%;--tone:${color}">
        <span>${number(i)}</span><span class="sr-only">${pair(...label)}</span></a>`).join('')}
    </div>
    <figcaption>${entries.map(([key,t],i)=>`<a href="${fallback(key)}" data-region="${key}" style="--tone:${t.color}"><b>${number(i)}</b>${pair(...t.label)}</a>`).join('')}</figcaption>
  </figure>`;
}
function listing(p) {
  const {question}=notes[p.id];
  return `<article class="pub-row" id="${p.id}" data-alias="${e(p.name)}" data-topic="${p.topic}" data-year="${p.year}" data-type="${p.type}" style="--tone:${topics[p.topic].color}">
    <a href="${paperUrl(p)}" class="pub-thumb" tabindex="-1" aria-hidden="true">${drawPaper(p.id)}</a>
    <div>
      <div class="pub-kicker"><time>${p.year}</time><b>${e(p.shortVenue)}</b>${pair(...topics[p.topic].label)}</div>
      <h3><a href="${paperUrl(p)}">${pair(...question)}</a></h3>
      <a class="pub-original" lang="en" href="${paperUrl(p)}">${e(p.title)}</a>
      ${byline(p)}${reference(p)}
      ${resources(p)}
    </div>
  </article>`;
}
function option(value,en,zh) {
  return `<option value="${value}" data-en="${e(en)}" data-zh="${e(zh)}">${e(en)}</option>`;
}
function library() {
  const years=[...new Set(papers.map(p=>p.year))];
  const journals=papers.filter(p=>p.type==='journal').length;
  return `<main id="main" class="site-width publications">
    <header class="pub-intro">
      <div class="pub-heading">
        <div class="pub-kicker"><a href="/about/">${pair(site.author,site.authorZh)}</a><span>2021 – ${years[0]}</span></div>
        <h1>${pair('Publications','研究论文')}</h1>
        <p>${pair('How does a robot find its way when every stretch of tunnel looks the same? My collaborators and I study perception, mapping and exploration. In each reading note, I propose a test that could change how we read the results.','隧道从头到尾都长得差不多，机器人靠什么认路？我和合作者从这样的难题出发，研究感知、建图与探索。每篇手记里，我都提出一个实验设想，看看换个条件，结论还能不能成立。')}</p>
        <div class="pub-actions"><a class="lime-button" href="#papers">${pair('Explore papers','浏览论文')}</a>${scholar()}</div>
        <dl class="pub-counts">${[[papers.length,'Papers','论文'],[journals,'Journal papers','期刊论文'],[papers.length-journals,'Conference papers','会议论文']].map(([n,en,zh])=>`<div><dt>${pair(en,zh)}</dt><dd>${n}</dd></div>`).join('')}</dl>
      </div>
      ${researchMap()}
    </header>
    <section id="papers" aria-labelledby="papers-heading">
      <div class="pub-tools">
        <h2 id="papers-heading" tabindex="-1">${pair('Papers','论文目录')}</h2>
        <div class="pub-filters" hidden>
          <label class="pub-query"><span class="sr-only">${pair('Search papers','检索论文')}</span>
            <svg viewBox="0 0 24 24" width="20" aria-hidden="true" stroke="currentColor" stroke-width="1.6" fill="none"><circle cx="10" cy="10" r="7"/><path d="m15 15 6 6"/></svg>
            <input type="search" placeholder="Search / 检索论文" data-placeholder-en="Title, author, DOI" data-placeholder-zh="标题、作者、DOI">
          </label>
          <label><span class="sr-only">${pair('Year','年份')}</span><select data-year-filter>${option('','All years','全部年份')}${years.map(y=>`<option>${y}</option>`).join('')}</select></label>
          <label><span class="sr-only">${pair('Publication type','发表类型')}</span><select data-type-filter>${option('','All types','全部类型')}${Object.entries(types).map(([k,label])=>option(k,...label)).join('')}</select></label>
        </div>
        <a class="pub-download" href="/publications/publications.bib" download>${pair('Download all','全部下载')} · BibTeX</a>
      </div>
      <div class="pub-catalog">
        <div class="pub-topics" hidden>
          ${Object.entries({all:{label:['All papers','全部论文'],color:'var(--lime)'},...topics}).map(([key,t])=>`<a id="${key}" href="#${key}" data-filter="${key}" style="--tone:${t.color}">${pair(...t.label)}<span>${papers.filter(p=>key==='all'||p.topic===key).length}</span></a>`).join('')}
        </div>
        <div class="pub-results">
          <div class="pub-status" hidden><span role="status"></span><button type="button">${pair('Clear filters','清空筛选')}</button></div>
          ${papers.map(listing).join('')}
        </div>
      </div>
    </section>
  </main>`;
}

function comparison(p) {
  return (comparisons[p.id] || []).map(({label,rows})=>{
    const max=Math.max(...rows.map(([,value])=>value));
    return `<figure class="pub-comparison">
      <figcaption>${pair(...label)}</figcaption>
      ${rows.map(([method,value])=>`<div>
        <span>${Array.isArray(method)?pair(...method):e(method)}</span><b>${e(value)}</b>
        <span class="pub-bar" aria-hidden="true" style="--length:${100*value/max}%"></span>
      </div>`).join('')}
    </figure>`;
  }).join('');
}

function keyframeBudget(source) {
  // Eq. (8), k = d = 4. Keep the fixed maximum between slider steps to avoid ties.
  const views=[['Wall','墙面',0.04],['Desk','书桌',0.08],['Window','窗户',0.13],['Door frame','门框',0.18]];
  const maxLoss=0.24, initial=views.at(-1)[2];
  return `<section id="keyframe-budget" class="pub-budget" aria-labelledby="budget-title">
    <div>
      <h2 id="budget-title">${pair('Four views, five updates','四个视角，五次优化')}</h2>
      <p>${pair('Suppose all four keyframes have used up their updates. Each gets one more. With the paper’s default divisor of 4, the quarter with the highest loss gets a second update. Here that leaves just one extra turn.','假设四个关键帧的优化次数刚好全部用完。下一轮，每帧先分到一次。按论文的默认设置（除数为 4），损失排在前四分之一的帧再分一次。四个视角里，只有一个能多算一次。')}</p>
      <p>${pair('What if the door frame comes into focus? Once its loss falls below the window’s, the extra turn goes to the window. Doubling the largest loss would still earn that view only two updates. Only the ranking matters here.','如果门框逐渐清晰，损失降到窗户之下，额外的一次就转给窗户。反过来，即使把最高的损失再翻一倍，这一帧也只分到两次。分配次数看的是损失排名。')}</p>
      <a href="${e(source)}#page=5">${pair('Allocation rule · Eq. (8)','分配规则 · 式 (8)')}</a>
    </div>
    <figure>
      <figcaption id="budget-caption">${pair('Illustrative losses · One allocation round','假设损失值 · 单轮分配示意')}</figcaption>
      <table aria-labelledby="budget-caption">
        <thead><tr><th scope="col">${pair('View','视角')}</th><th scope="col">${pair('Last loss','最近损失')}</th><th scope="col">${pair('Updates','优化次数')}</th></tr></thead>
        <tbody>${views.map(([en,zh,loss])=>`<tr${loss===initial?' class="has-extra"':''}>
          <th scope="row">${pair(en,zh)}</th>
          <td><div><span class="pub-bar" style="--length:${100*loss/maxLoss}%" aria-hidden="true"></span><span data-loss>${loss.toFixed(2)}</span></div></td>
          <td data-updates>${loss===initial?2:1}</td>
        </tr>`).join('')}</tbody>
      </table>
      <label hidden>${pair('Door frame loss','门框损失')}<input id="door-loss" type="range" min="0.02" max="${maxLoss}" step="0.02" value="${initial}"></label>
      <div role="status" aria-atomic="true">
        <span>${pair('The door frame gets the extra update.','门框多分到一次优化。')}</span>
        <span hidden>${pair('The window gets the extra update.','窗户多分到一次优化。')}</span>
      </div>
    </figure>
  </section>`;
}

function experiment({question,method,criterion}) {
  return `<section class="pub-experiment" id="experiment" aria-labelledby="experiment-heading">
    <header>
      <div class="pub-label">${pair('My proposed test','我的实验设想')}</div>
      <h2 id="experiment-heading">${pair(...question)}</h2>
    </header>
    <dl>
      <dt>${pair('Set up the comparison','设置对照')}</dt>
      <dd>${pair(...method)}</dd>
      <dt>${pair('Interpret the outcome','如何判断')}</dt>
      <dd>${pair(...criterion)}</dd>
    </dl>
  </section>`;
}

function reading(p) {
  const note=notes[p.id], topic=topics[p.topic];
  const related=papers.filter(q=>q.topic===p.topic && q!==p);
  const charts=comparison(p);
  return `<main id="main" class="site-width publications pub-reader" style="--tone:${topic.color}">
    <nav class="pub-trail" aria-label="Publications / 研究论文"><a href="/publications/">${pair('Publications','研究论文')}</a>
      <a href="/publications/#${p.topic}">${pair(...topic.label)}</a><span lang="en">${e(p.name)} · ${e(p.shortVenue)} · ${p.year}</span></nav>
    <header class="pub-reader-head">
      <h1>${pair(...note.question)}</h1>
      <a class="pub-guide" href="/about/">${pair('Reading notes by '+site.author,site.authorZh+' · 论文手记')}</a>
      <p>${pair(...note.lead)}</p>
      <div class="pub-actions"><a class="lime-button" href="${doiUrl(p)}">${pair('Read paper','阅读原文')}</a>
      ${p.id==='cartgs'?`<a href="#keyframe-budget">${pair('Try the scheduler','试试关键帧调度')}</a>`:''}
      <a href="#experiment">${pair('Proposed test','验证方案')}</a>
      <a href="#citation">${pair('Citation','引用信息')}</a>${scholar()}</div>
    </header>
    <section class="pub-method" aria-labelledby="method-heading">
      <figure>
        <div class="pub-plate">
          ${drawPaper(p.id)}
          ${note.steps.map(({name},i)=>`<button hidden type="button" class="pub-marker" style="${marker(p.id,i)}" data-step="${i}" aria-controls="part-${i}" aria-pressed="false"><span>${number(i)}</span><span class="sr-only">${pair(...name)}</span></button>`).join('')}
        </div>
        <figcaption><span lang="en">${e(p.name)}</span> · ${pair('Schematic','原理示意')}<span class="pub-caption"></span></figcaption>
      </figure>
      <div class="pub-steps">
        <h2 id="method-heading">${pair('How it works','方法图解')}</h2>
        ${note.steps.map(({name,text},i)=>`<section class="pub-step" id="part-${i}" data-section="${i}">
          <h3><button type="button" data-step="${i}" aria-pressed="false" disabled><span>${number(i)}</span>${pair(...name)}</button></h3>
          <p>${pair(...text)}</p>
        </section>`).join('')}
      </div>
    </section>
    ${p.id==='cartgs'?keyframeBudget(note.source):''}
    <section class="pub-evidence">
      <div><h2>${pair('Reported results','论文结果')}</h2><p>${pair(...note.evidence)}</p>
        <a href="${e(note.source)}">${(note.source.includes('arxiv.org/')?pair('Author manuscript','作者公开稿'):pair('Source','查阅来源'))} · ${e(new URL(note.source).hostname)}</a></div>
      <div><h2>${pair('Limits','结论的边界')}</h2><p>${pair(...note.limit)}</p></div>
      ${charts?`<div class="pub-plots">${charts}</div>`:''}
    </section>
    ${experiment(note.experiment)}
    <section id="citation">
      <h2>${pair('Published paper','正式发表版本')}</h2>
      <h3 lang="en"><a href="${doiUrl(p)}">${e(p.title)}</a></h3>
      ${byline(p)}${reference(p)}${resources(p,true)}
    </section>
    ${signature()}
    <section class="pub-next">
      <h2>${pair('Related papers','同方向论文')}</h2>
      ${related.map(q=>`<a href="${paperUrl(q)}"><b>${e(q.name)}</b>${pair(...notes[q.id].question)}</a>`).join('')}
    </section>
  </main>`;
}

export function publicationSearch() {
  return papers.map(p=>{
    const n=notes[p.id];
    return {kind:'publication',url:paperUrl(p),date:String(p.year),title:p.title,titleEn:p.title,
      category:'publications',categoryEn:'Publications',categoryZh:'研究论文',
      descriptionEn:n.question[0],description:n.question[1],
      tags:[p.name,p.shortVenue,...topics[p.topic].label,...types[p.type]],
      searchText:[p.doi,...p.authors,p.venue,...n.lead,...n.steps.flatMap(s=>[...s.name,...s.text]),...n.experiment.question].join(' ')};
  });
}
function schema(p) {
  return {'@type':'ScholarlyArticle', name:p.title, url:doiUrl(p), identifier:p.doi, datePublished:String(p.onlineYear||p.year),
    author:p.authors.map(name=>({'@type':'Person',name})), isPartOf:{'@type':p.type==='journal'?'Periodical':'CreativeWork',name:p.venue}};
}
export function publicationPages(shell) {
  const pages=new Map();
  function add(url,metadata,body,entity) {
    const html=shell({title:metadata[0],active:'publications',url,body,
      extraHead:'<link rel="stylesheet" href="/assets/publications.css">',
      extraScripts:'<script type="module" src="/assets/publications.js"></script>'});
    pages.set(url,{html,metadata,entity});
  }
  add('/publications/',['Publications by Dapeng Feng','冯大鹏的研究论文',
    'Explore Dapeng Feng’s papers on perception, mapping, datasets and robotic exploration since 2021, with interactive figures and citations.',
    '冯大鹏自 2021 年起正式发表的论文，涵盖三维感知、定位与建图、数据集和主动探索，附交互图解与引用。'],
    library(),{'@type':'ItemList',itemListElement:papers.map((p,i)=>({'@type':'ListItem',position:i+1,url:site.url+paperUrl(p),item:schema(p)}))});
  for(const p of papers) {
    const {question,lead}=notes[p.id];
    add(paperUrl(p),[p.title,p.name+' · '+question[1],...lead],reading(p),schema(p));
  }
  return pages;
}
