import * as cheerio from 'cheerio';
import sharp from 'sharp';
import {seal} from './profile.mjs';
import {editorial} from './editorial-views.mjs';
import {site, categories, escape as e} from './config.mjs';

const pageInfo = {
  '/': [`${site.author} · ${editorial.about.role.en}`, `${site.authorZh} · ${editorial.about.role.zh}`, site.descriptionEn, site.description],
  '/projects/': ['Projects and datasets', '项目与数据', 'Explore robotics software, multi-sensor datasets and reproducible parallel computing benchmarks from Dapeng Feng and collaborators.', '浏览冯大鹏参与的机器人研究项目、多传感器数据集，以及并行计算压测的源码和数据。'],
  '/blog/': ['Knowledge notebook', '知识库', 'Browse bilingual notes on mathematics, physics, systems programming, and reproducible benchmarks.', '浏览数学、物理、系统编程与可复现基准测试的中英双语笔记。'],
  '/categories/': ['Knowledge categories', '知识分类', 'Find visual notes by subject: mathematics and algorithms, physics and models, systems and performance, and benchmarks.', '按主题查找可视化笔记：数学与算法、物理与模型、系统与性能、基准测试。'],
  '/archive/': ['Article timeline', '文章时间线', 'Explore all notes by their first publication date, from earlier algorithm notes to interactive visual essays.', '按首次发布日期浏览全部笔记，从早期算法记录到交互式可视化长文。'],
  '/about/': ['About Dapeng Feng', '关于冯大鹏', 'How Dapeng Feng studies robot perception, tests engineering decisions and writes about the world around him.', '认识冯大鹏，了解他如何研究机器人感知、验证工程判断，记录旅途中的见闻。'],
  '/404.html': ['Page not found', '页面未找到', 'This page could not be found. Browse the knowledge notebook to continue exploring.', '未找到此页面，可前往知识库继续探索。'],
};
const bilingual = (en, zh) => en === zh ? en : `${en} / ${zh}`;
const absolute = path => site.url + path;
function sharingImage(post,url) {
  const work=editorial.works.find(w=>w.url===url);
  return `/assets/social/${post?.slug || (work ? 'work-'+work.anchor : 'site')}.png`;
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
  $('title').text(`${title} · FENG`).attr('data-en', `${titleEn} · FENG`).attr('data-zh', `${titleZh} · FENG`);
  $('link[rel="canonical"]').attr('href', canonical);
  meta('name', 'description', description);
  meta('name', 'author', `${site.author} / ${site.authorZh}`);
  meta('name', 'robots', url === '/404.html' ? 'noindex,follow' : 'index,follow,max-image-preview:large');
  for (const [name, value] of [['google-site-verification', process.env.GOOGLE_SITE_VERIFICATION], ['msvalidate.01', process.env.BING_SITE_VERIFICATION]]) {
    if (value?.trim()) meta('name', name, value.trim());
  }
  for (const [key, value] of Object.entries({title, description, url: canonical, type: post ? 'article' : 'website', site_name: 'FENG / Knowledge Lab', image, 'image:type': 'image/png', 'image:width': '1200', 'image:height': '630', 'image:alt': title})) meta('property', `og:${key}`, value);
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
    {'@type': 'WebSite', '@id': websiteId, url: absolute('/'), name: 'FENG / Knowledge Lab', alternateName: 'FENG / 知识实验室', inLanguage: ['en', 'zh-CN'], author: {'@id': personId}},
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

// Render the same editorial plates used on the homepage into static social cards.
// Crawlers can display the image without the site's CSS, JavaScript or web fonts.
export async function writeSharingImages(posts,write) {
  const art = sharp('content/assets/profile/works.webp');
  const {width,height} = await art.metadata();
  const side = width / 3;
  if (side !== height || editorial.works.length !== 3) throw Error('Expected three square panels for the profile artwork');
  const cards = new Map([['/',null], ...posts.map(post=>[post.url,post])]);
  for (const work of editorial.works) if (!cards.has(work.url)) cards.set(work.url,null);
  for (const [url,post] of cards) {
    const index = editorial.works.findIndex(w=>w.url===url);
    const png = index < 0 && post
      ? await articleCard(post)
      : await profileCard(art,side,index);
    await write(sharingImage(post,url).slice(1),png);
  }
}

const sealAt = (x,y,size) => seal.replace('<svg ', `<svg x="${x}" y="${y}" width="${size}" height="${size}" `);
async function profileCard(art,side,index) {
  const work=editorial.works[index];
  const picture=art.clone();
  if (work) picture.extract({left:index*side,top:0,width:side,height:side});
  const illustration=await picture.resize(work?510:1152).png().toBuffer();
  const title=work?.title.en || site.author;
  const lines=[];
  for (const word of work?.text.en.split(' ') || []) {
    if (!lines.length || lines.at(-1).length+word.length>35) lines.push(word);
    else lines[lines.length-1]+=' '+word;
  }
  const typeface='DejaVu Serif,Georgia,serif';
  const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="630">
    ${sealAt(58,48,60)}
    <g font-family="${typeface}" fill="#f0f2ea">
      <text x="140" y="94" font-size="${work?42:50}">${e(site.author)}</text>
      <text x="1140" y="89" font-size="25" fill="#e4bf86" text-anchor="end">${e(work?.type.en || editorial.about.role.en)}</text>
      ${work?`<text x="58" y="264" font-size="${title.length>17?49:72}">${e(title)}</text>
      ${lines.map((line,i)=>`<text x="60" y="${340+i*46}" font-size="29" fill="#d4decc">${e(line)}</text>`).join('')}`:''}
      <path d="M60 530H1140" stroke="#43513d"/>
      <text x="60" y="588" fill="#baeaa3" font-size="28">${e(work?.action.en || editorial.mission.title.en)}</text>
      <text x="1140" y="588" text-anchor="end" fill="#bdc7b5" font-size="24">${new URL(site.url).hostname}</text>
    </g>
  </svg>`;
  return sharp({create:{width:1200,height:630,channels:3,background:'#09100b'}})
    .composite([{input:illustration,top:work?60:127,left:work?665:24},{input:Buffer.from(svg)}])
    .png().toBuffer();
}

async function articleCard(post) {
  const title = post.titleEn || post.title;
  const words = title.split(/\s+/), lines = [];
  for (const word of words) {
    if (!lines.length || `${lines.at(-1)} ${word}`.length > 34) lines.push(word);
    else lines[lines.length - 1] += ` ${word}`;
  }
  const size = lines.length > 3 ? 45 : 58;
  const step = size + 16;
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="630"><rect width="1200" height="630" fill="#101310"/><path d="M72 124H1128M72 520H1128" stroke="#43513d"/>${sealAt(1064,42,64)}<g font-family="DejaVu Sans,Arial,sans-serif"><text x="72" y="88" fill="#c0f47b" font-size="26">FENG / KNOWLEDGE LAB</text>${lines.map((line, i) => `<text x="72" y="${215 + i * step}" fill="#f0f2ea" font-size="${size}" font-weight="bold">${e(line)}</text>`).join('')}<text x="72" y="483" fill="#b2bba9" font-size="24">${e(`${post.date}   /   ${post.category.toUpperCase()}`)}</text><text x="72" y="573" fill="#b2bba9" font-size="25">${site.author}</text><text x="1128" y="573" text-anchor="end" fill="#c0f47b" font-size="25">dapengfeng.github.io</text></g></svg>`;
  return sharp(Buffer.from(svg)).png().toBuffer();
}
