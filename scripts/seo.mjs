import * as cheerio from 'cheerio';
import sharp from 'sharp';
import {artwork} from './illustrations.mjs';
import {linkPreview,postArt,localArt,sectionName} from './sharing-assets.mjs';
import {collectSeries} from './series.mjs';
import {drawPaper} from './publication-figures.mjs';
import {papers,publicationSearch} from './publications.mjs';
import {editorial} from './editorial-views.mjs';
import {site, categories} from './config.mjs';

const pageInfo = {
  '/': [`${site.author} · ${editorial.about.role.en}`, `${site.authorZh} · ${editorial.about.role.zh}`, site.descriptionEn, site.description],
  '/projects/': ['Projects and datasets', '项目与数据', 'Explore robotics software, multi-sensor datasets and reproducible parallel computing benchmarks from Dapeng Feng and collaborators.', '浏览冯大鹏参与的机器人研究项目、多传感器数据集，以及并行计算压测的源码和数据。'],
  '/blog/': ['Dapeng Feng’s notebook', '冯大鹏的笔记', 'Follow a question into the code, measurements or photographs behind it. Browse Dapeng Feng’s bilingual essays and series.', '从一个问题出发，走进背后的代码、实测数据或旅行现场。浏览冯大鹏的双语文章与专题。'],
  '/categories/': ['Topics', '按主题阅读', 'Explore Dapeng Feng’s writing on mathematics, physics, computation, benchmarking, neuroscience, finance and travel.', '按数学、物理、系统、基准测试、神经科学、金融与旅行浏览冯大鹏的文章。'],
  '/archive/': ['Chronology', '写作时间线', 'Read Dapeng Feng’s essays in order of first publication, from early notes on algorithms to interactive studies of perception and computation.', '按首次发表时间读冯大鹏的笔记，从早期算法记录到感知与计算的交互实验。'],
  '/about/': ['About Dapeng Feng', '关于冯大鹏', 'How Dapeng Feng studies robot perception, tests engineering decisions and writes about the world around him.', '认识冯大鹏，了解他如何研究机器人感知、验证工程判断，记录旅途中的见闻。'],
  '/404.html': ['Page not found', '页面未找到', 'This page could not be found. Browse the knowledge notebook to continue exploring.', '未找到此页面，可前往知识库继续探索。'],
};
const bilingual = (en, zh) => en === zh ? en : `${en} / ${zh}`;
const absolute = path => site.url + path;
function sharingImage(post,url) {
  const work=editorial.works.find(w=>w.url===url);
  const collection=/^\/(series|publications)\/([a-z0-9-]+)\/$/.exec(url);
  let key='site';
  if(post)key=post.slug;
  else if(work)key='work-'+work.anchor;
  else if(collection)key=collection[1]+'/'+collection[2];
  else if(url.startsWith('/math/'))key='daily-math';
  else if(url==='/publications/')key='publications';
  return `/assets/social/${key}.png`;
}
const json = value => JSON.stringify(value).replace(/</g, '\\u003c');

// One canonical bilingual document; no fictitious hreflang alternatives for UI modes.
export function optimizePage(html, url, post, pageMetadata, researchEntity) {
  const $ = cheerio.load(html);
  const info = post ? [post.titleEn, post.title, post.descriptionEn, post.description] : pageMetadata || pageInfo[url];
  if (!info || info.some(value => typeof value !== 'string' || !value.trim())) throw Error(`Missing bilingual search metadata: ${url}`);
  const [titleEn, titleZh, descriptionEn, descriptionZh] = info;
  const title = bilingual(titleEn, titleZh), description = bilingual(descriptionEn, descriptionZh);
  const canonical = absolute(url), image = absolute(sharingImage(post,url));
  function meta(attribute, key, value) {
    $(`meta[${attribute}="${key}"]`).remove();
    $('head').append($('<meta>').attr(attribute, key).attr('content', value));
  }
  const en=titleEn.includes(site.author)?titleEn:`${titleEn} · ${site.author}`;
  const zh=titleZh.includes(site.authorZh)?titleZh:`${titleZh} · ${site.authorZh}`;
  $('title').text(bilingual(en,zh)).attr('data-en',en).attr('data-zh',zh);
  $('link[rel="canonical"]').attr('href', canonical);
  meta('name', 'description', description);
  meta('name', 'author', `${site.author} / ${site.authorZh}`);
  meta('name', 'robots', url === '/404.html' ? 'noindex,follow' : 'index,follow,max-image-preview:large');
  for (const [name, value] of [['google-site-verification', process.env.GOOGLE_SITE_VERIFICATION], ['msvalidate.01', process.env.BING_SITE_VERIFICATION]]) {
    if (value?.trim()) meta('name', name, value.trim());
  }
  for (const [key, value] of Object.entries({title, description, url: canonical, type: post ? 'article' : 'website', site_name: bilingual(site.author,site.authorZh), image, 'image:type': 'image/png', 'image:width': '1200', 'image:height': '630', 'image:alt': title})) meta('property', `og:${key}`, value);
  for (const [key, value] of Object.entries({card: 'summary_large_image', creator: '@' + new URL(site.x).pathname.slice(1), title, description, image, 'image:alt': title})) meta('name', `twitter:${key}`, value);
  if (post) {
    meta('property', 'article:published_time', post.date);
    meta('property', 'article:modified_time', post.updated || post.date);
    meta('property', 'article:author', absolute('/about/'));
    $('.article-byline>span').filter((_, node) => $(node).text().includes(site.author)).wrapInner('<a href="/about/" rel="author"></a>');
  }

  const personId = absolute('/about/#person'), websiteId = absolute('/#website'), pageId = `${canonical}#webpage`;
  const graph = [
    {'@type': 'Person', '@id': personId, name: site.author, alternateName: site.authorZh, url: absolute('/about/'), jobTitle: editorial.about.role.en, sameAs: [site.github, site.scholar, site.x]},
    {'@type': 'WebSite', '@id': websiteId, url: absolute('/'), name: site.author, alternateName: site.authorZh, inLanguage: ['en', 'zh-CN'], author: {'@id': personId}},
    {'@type': url === '/about/' ? 'AboutPage' : post || url === '/' || url === '/404.html' ? 'WebPage' : 'CollectionPage', '@id': pageId, url: canonical, name: title, description, inLanguage: ['en', 'zh-CN'], isPartOf: {'@id': websiteId}, primaryImageOfPage: {'@type': 'ImageObject', url: image, width: 1200, height: 630}},
  ];
  if (url === '/about/') graph[2].mainEntity = {'@id': personId};
  if (researchEntity) {
    graph[2].mainEntity = researchEntity;
    graph[2]['@type'] = url === '/publications/' ? 'CollectionPage' : 'WebPage';
  }
  if (url !== '/' && url !== '/404.html') {
    const trail = [{name: 'Home / 首页', item: absolute('/')}];
    if (post) trail.push({name: 'Knowledge notebook / 知识库', item: absolute('/blog/')});
    trail.push({name: title, item: canonical});
    graph[2].breadcrumb = {'@id': `${canonical}#breadcrumb`};
    graph.push({'@type': 'BreadcrumbList', '@id': `${canonical}#breadcrumb`, itemListElement: trail.map((item, i) => ({'@type': 'ListItem', position: i + 1, ...item}))});
  }
  if (post) {
    // Cite only actual links explicitly placed in reference sections or marked by the author.
    let sourceLinks = $('.article-body #references a[href], .article-body .sources-grid a[href], .article-body a[data-citation]');
    $('.article-body h2#references').each((_, heading) => {
      sourceLinks = sourceLinks.add($(heading).nextUntil('h2').find('a[href]'));
    });
    const citations = [...new Set(sourceLinks.map((_, node) => $(node).attr('href')).get().filter(href => /^https?:\/\//.test(href)))];
    const section = categories.find(category => category.id === post.category);
    graph[2].mainEntity = {'@id': `${canonical}#article`};
    graph.push({'@type': 'BlogPosting', '@id': `${canonical}#article`, url: canonical, headline: title, description, inLanguage: ['en', 'zh-CN'], author: {'@id': personId}, publisher: {'@id': personId}, mainEntityOfPage: {'@id': pageId}, datePublished: post.date, dateModified: post.updated || post.date, image: [image], articleSection: bilingual(section.en, section.name), keywords: post.tags, ...(citations.length ? {citation: citations} : {}), hasPart: post.headings.filter(h => h.level === 2).map(h => ({'@type': 'WebPageElement', name: h.titleEn ? bilingual(h.titleEn, h.titleZh || h.titleEn) : h.title, url: `${canonical}#${encodeURIComponent(h.id)}`}))});
  }
  $('script[type="application/ld+json"]').remove();
  $('head').append(`<script type="application/ld+json">${json({'@context': 'https://schema.org', '@graph': graph})}</script>`);
  return $.html();
}

// Render local artwork and text together. Crawlers do not need CSS or JavaScript.
const titles=(en,zh)=>[{text:en,size:52,bold:true},{text:zh,size:35,gap:23}];

export async function writeSharingImages(posts,write) {
  const save=async (url,post,card)=>write(sharingImage(post,url).slice(1),await linkPreview(card));
  const featured=new Set(editorial.works.map(w=>w.url));
  const art=sharp('content/assets/profile/works.webp');
  const {width,height}=await art.metadata();
  if(width!==3*height||editorial.works.length!==3)throw Error('Expected three square panels for the profile artwork');
  await save('/',null,{
    visual:{input:await art.toBuffer()},
    kicker:editorial.about.role.en,
    footer:bilingual(editorial.mission.title.en,editorial.mission.title.zh)
  });
  for(const [i,work] of editorial.works.entries()){
    const panel=await art.clone().extract({left:i*height,top:0,width:height,height}).png().toBuffer();
    await save(work.url,posts.find(p=>p.url===work.url),profileCard(work,panel));
  }
  for(const post of posts){
    if(featured.has(post.url))continue;
    await save(post.url,post,{
      visual:postArt(post),
      kicker:post.date.replaceAll('-','.'),
      lines:titles(post.titleEn,post.title),
      footer:sectionName(post)
    });
  }
  for(const group of collectSeries(posts)){
    const src=artwork('series-'+group.id);
    await save(group.url,null,{
      visual:src?localArt(src):postArt(group.posts[0]),
      kicker:'Series   /   学习专题',
      lines:titles(group.titleEn,group.title),
      footer:`${group.posts.length} ${group.posts.length===1?'article':'articles'}   /   共 ${group.posts.length} 篇`
    });
  }
  await save('/math/',null,{
    visual:localArt(artwork('daily-math')),
    kicker:'Mathematics   /   数学',
    lines:titles('Daily mathematics','每日数学'),
    footer:'Equations in motion   /   看公式如何变成图形'
  });
  await save('/publications/',null,{
    visual:localArt('/assets/content/publications/lidar-town.webp'),
    kicker:'Research   /   研究',
    lines:titles('Publications','研究论文'),
    footer:editorial.about.role.en
  });
  const questions=new Map(publicationSearch().map(item=>[item.url,item]));
  for(const paper of papers){
    const url=`/publications/${paper.id}/`;
    if(featured.has(url))continue;
    const question=questions.get(url);
    const svg=cheerio.load(drawPaper(paper.id),{xml:true})('svg').attr('xmlns','http://www.w3.org/2000/svg');
    await save(url,null,{
      visual:{input:Buffer.from(svg.toString())},
      kicker:paper.shortVenue+'   /   '+paper.year,
      lines:[{text:paper.name,size:56,bold:true},{text:question.descriptionEn,size:33,gap:27},{text:question.description,size:27,gap:16}],
      footer:'Research   /   研究论文'
    });
  }
}

function profileCard(work,panel){
  return {
    visual:{input:panel},
    kicker:bilingual(work.type.en,work.type.zh),
    lines:[...titles(work.title.en,work.title.zh),{text:work.text.en,size:29,gap:24},{text:work.text.zh,size:26,gap:12}],
    footer:bilingual(work.action.en,work.action.zh)
  };
}
