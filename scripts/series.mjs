import {load} from 'cheerio';
import {escape as e} from './config.mjs';

export function collectSeries(posts) {
 const groups=new Map();
 for(const post of posts){
  const s=post.series;if(!s)continue;
  if(!/^[a-z0-9]+(?:-[a-z0-9]+)*$/.test(s.id||'')||!s.title?.trim()||!s.titleEn?.trim()||!Number.isInteger(s.part)||s.part<1)throw Error(`${post.slug}: series requires id, bilingual titles, and a positive integer part`);
  if(!groups.has(s.id))groups.set(s.id,{id:s.id,title:s.title,titleEn:s.titleEn,url:`/series/${s.id}/`,posts:[],roadmap:new Map()});
  const group=groups.get(s.id);
  if(group.title!==s.title||group.titleEn!==s.titleEn)throw Error(`Inconsistent series title: ${s.id}`);
  if(group.posts.some(p=>p.series.part===s.part))throw Error(`Duplicate series part: ${s.id}/${s.part}`);
  if(s.roadmap!==undefined&&!Array.isArray(s.roadmap))throw Error(`${post.slug}: series roadmap must be an array`);
  for(const entry of s.roadmap||[]){
   if(!Number.isInteger(entry.part)||entry.part<1||!entry.title?.trim()||!entry.titleEn?.trim())throw Error(`${post.slug}: roadmap requires a positive part and bilingual titles`);
   const hasDescription=entry.description!==undefined||entry.descriptionEn!==undefined;
   if(hasDescription&&(typeof entry.description!=='string'||typeof entry.descriptionEn!=='string'||!entry.description.trim()||!entry.descriptionEn.trim()))throw Error(`${post.slug}: roadmap descriptions require both languages`);
   const previous=group.roadmap.get(entry.part);
   if(previous&&(previous.title!==entry.title||previous.titleEn!==entry.titleEn))throw Error(`Conflicting roadmap part: ${s.id}/${entry.part}`);
   if(previous?.description&&hasDescription&&(previous.description!==entry.description||previous.descriptionEn!==entry.descriptionEn))throw Error(`Conflicting roadmap description: ${s.id}/${entry.part}`);
   group.roadmap.set(entry.part,{...previous,...entry});
  }
  group.posts.push(post);
 }
 return [...groups.values()].map(group=>({...group,posts:group.posts.sort((a,b)=>a.series.part-b.series.part)}));
}
const introductions = {
 'optimizer-methods': [
   'A small step avoids overshooting on steep ground but barely moves on a flat slope. Follow the updates, from momentum to matrix methods, then compare what the training runs actually measured.',
   '步子小了，在陡坡上能站稳，在缓坡上却走不动。从动量到矩阵优化，先算每一步怎么走，最后回到训练记录，看看省下了多少计算。'
 ],
 'reading-financial-statements': [
   'How much of a company’s profit can its owners take home without weakening the business? Follow the cash from a single shop to the annual reports of five insurers.',
   '一家公司赚到的钱，有多少能交给股东，又不伤及明年的生意？从一家小店的三张表读起，再把同样的问题带到五家保险公司的财报里。'
 ],
 'roadster-engineering': [
   'What would it take to reach 60 mph in one second, twice in a row? Work backward from the speed target to the tires, powertrain, gas supply and heat that must leave the car.',
   '假设一辆车能在一秒内加速到 60 英里每小时，多久能再来一次？从速度目标倒推，逐项核算轮胎、电驱、储气和散热的限制。'
 ],
 'pytorch-internals': [
   'What happens between a line of Python and the GPU running a kernel? Trace a matrix product through storage, dispatch, automatic differentiation and compilation.',
   '写下一行矩阵乘法，GPU 怎样接到这份工作？跟着一次调用读源码，看张量如何存放，算子如何分发，梯度如何回传，编译器又改写了什么。'
 ]
};
export function seriesMetadata(group){
 if(introductions[group.id])return [group.titleEn,group.title,...introductions[group.id]];
 return [group.titleEn,group.title,`Read ${group.titleEn} in order, following the questions developed in each installment.`,`按期阅读《${group.title}》，沿着每一期的问题逐步展开。`];
}

// Resolve roadmap entries from published metadata, without article-specific URLs.
export function renderSeriesPreviews(post, posts) {
 if(!post.html.includes('data-series-preview'))return post.html;
 const $=load(post.html,null,false),groups=collectSeries(posts);
 const pair=(en,zh)=>`<span data-lang="en" lang="en">${e(en)}</span><span data-lang="zh" lang="zh-CN">${e(zh)}</span>`;
 $('[data-series-preview]').each((_,element)=>{
  const preview=$(element),id=preview.attr('data-series-preview')||post.series?.id;
  const group=groups.find(g=>g.id===id);
  if(!group)throw Error(`${post.slug}: unknown preview series ${id}`);
  const planned=new Map(group.roadmap),explicit=new Set();
  preview.children('[data-series-part]').each((_,entry)=>{
   const node=$(entry),part=Number(node.attr('data-series-part'));
   if(!Number.isInteger(part)||part<1||explicit.has(part))throw Error(`${post.slug}: invalid or duplicate preview part ${part}`);
   explicit.add(part);
   planned.set(part,{titleEn:node.find('[data-lang=en]').first().text(),title:node.find('[data-lang=zh]').first().text()});
  });
  const published=new Map(group.posts.map(p=>[p.series.part,p]));
  const parts=[...new Set([...planned.keys(),...published.keys()])].sort((a,b)=>a-b);
  preview.addClass('series-preview').html(parts.map(part=>{
   const item=published.get(part),titles=item||planned.get(part);
   const contents=`<b>${String(part).padStart(2,'0')}</b><span class="series-preview-title">${pair(titles.titleEn,titles.title)}</span><span class="series-preview-status">${item?`<time datetime="${e(item.date)}">${e(item.date)}</time>`:pair('Planned','待发布')}</span>`;
   return item?`<a data-series-part="${part}" data-state="published" href="${e(item.url)}"${item.slug===post.slug?' aria-current="page"':''}>${contents}</a>`:`<div data-series-part="${part}" data-state="planned">${contents}</div>`;
  }).join(''));
 });
 return $.html();
}
