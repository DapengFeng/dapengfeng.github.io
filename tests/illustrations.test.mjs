import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import test from 'node:test';
import {load} from 'cheerio';
import sharp from 'sharp';
import {articleImage,artwork} from '../scripts/illustrations.mjs';
import {loadContent} from '../scripts/content.mjs';
import {collectSeries} from '../scripts/series.mjs';

const html=async url=>load(await readFile('dist'+url+(url.endsWith('/')?'index.html':''),'utf8'));

test('technical drawings are distinct local 3:2 plates and travel keeps its photographs',async()=>{
  const posts=await loadContent();
  const files=new Set();
  const keys=['daily-math','cartgs',...collectSeries(posts).map(group=>'series-'+group.id)];
  for(const post of posts){
    if(post.category==='travel'){
      assert.ok(post.cover,post.slug);
      assert.equal(articleImage(post),post.cover);
    } else if(artwork(post.slug)) keys.push(post.slug);
  }
  for(const key of keys){
    const src=artwork(key);
    assert.ok(src,key);
    const file=await readFile('dist'+src);
    const {format,width,height}=await sharp(file).metadata();
    assert.deepEqual([format,width,height],['webp',960,640],key);
    const content=file.toString('base64');
    assert.ok(!files.has(content),'Duplicate artwork at '+src);
    files.add(content);
  }
});

test('article and series covers lead to the matching work in both languages',async()=>{
  const posts=await loadContent();
  const shortcuts=JSON.parse(await readFile('content/reading-links.json','utf8'));
  const library=await html('/blog/');
  const images=new Set();
  for(const [slug,link] of Object.entries(shortcuts)){
    const post=posts.find(p=>p.slug===slug);
    assert.ok(post,'Unknown article '+slug);
    const src=articleImage(post);
    assert.ok(src && !images.has(src),'Missing or duplicate illustration for '+slug);
    images.add(src);
    const $=await html(post.url);
    const first=$('.article-heading .essay-plate');
    assert.equal(first.attr('href'),'#'+link.anchor,slug);
    assert.equal(first.find('img').attr('src'),src);
    const target=$('#article-content [id]').filter((_,el)=>el.attribs.id===link.anchor);
    assert.equal(target.length,1,slug);
    assert.equal(target.closest('[data-lang]').length,0,slug+' must use a shared language target');
    for(const lang of ['en','zh']){
      assert.ok(link[lang]?.trim());
      assert.equal(first.find(`[data-lang="${lang}"]`).text(),link[lang]);
    }
    if(!post.archiveOnly)assert.equal(library(`.card-link[href="${post.url}"] .ink-plate`).attr('src'),src);
    assert.equal($('.author-colophon a.colophon-name').attr('href'),'/about/');
  }
  for(const group of collectSeries(posts)){
    const src=artwork('series-'+group.id);
    if(!src)continue;
    assert.ok(!images.has(src));
    images.add(src);
    assert.equal(library(`.series-links a[href="${group.url}"] img`).attr('src'),src);
    const page=await html(group.url);
    assert.equal(page('.series-intro img').attr('src'),src);
    assert.deepEqual(page('.series-episodes .ink-plate').map((_,el)=>el.attribs.src).get(),
      group.posts.map(articleImage).filter(Boolean));
  }
});

test('responsive covers and photos reference real, correctly sized local files',async()=>{
  const checked=new Map();
  for (const url of ['/','/blog/','/archive/','/publications/','/about/',
    '/blog/jiuzhaigou-water-and-mountains.html','/blog/chaoshan-streets-and-sea.html']) {
    const $=await html(url);
    const images=$('.ink-plate,.pub-landscape img,.travel-photo img,.about-grid img');
    assert.ok(images.length,url);
    for(const el of images.toArray()){
      const img=$(el),src=img.attr('src');
      assert.ok(img.attr('sizes'),src);
      assert.ok(img.attr('width') && img.attr('height'),src);
      if (img.attr('sizes').startsWith('auto')) assert.equal(img.attr('loading'),'lazy',src);
      const candidates=img.attr('srcset').split(', ');
      assert.ok(candidates.length>=2,src);
      let previous=0;
      for(const candidate of candidates){
        const [path,descriptor]=candidate.split(' ');
        assert.ok(path.startsWith('/assets/'),candidate);
        if(!checked.has(path)) checked.set(path,(await sharp('dist'+path).metadata()).width);
        const width=checked.get(path);
        assert.equal(descriptor,width+'w',candidate);
        assert.ok(width>previous,candidate);
        previous=width;
      }
      if(url==='/archive/') assert.ok(candidates[0].endsWith(' 160w'),src);
      if(img.closest('.travel-photo').length) assert.ok(!img.attr('sizes').startsWith('auto'),src);
    }
  }
  const index=JSON.parse(await readFile('dist/search-index.json','utf8'));
  for (const entry of index.filter(item=>item.kind==='article' && item.cover)) {
    assert.equal(checked.get(entry.cover),160,entry.slug);
  }
});

test('the research map has a smaller first-screen option and recent thumbnails are lazy',async()=>{
  const map=(await html('/publications/'))('.pub-landscape img');
  assert.equal(map.attr('fetchpriority'),'high');
  const mobile=map.attr('srcset').split(', ').find(item=>item.endsWith(' 768w')).split(' ')[0];
  const original=await readFile('dist'+map.attr('src'));
  assert.ok((await readFile('dist'+mobile)).length < original.length/2);
  const home=await html('/');
  assert.equal(home('.recent-notes img[loading="lazy"]').length,4);
  const library=await html('/blog/');
  assert.equal(library('.series-links [fetchpriority="high"]').length,0);
});
