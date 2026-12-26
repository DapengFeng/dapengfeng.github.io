import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import test from 'node:test';
import {load} from 'cheerio';
import {articleImage,artwork} from '../scripts/illustrations.mjs';
import {loadContent} from '../scripts/content.mjs';
import {collectSeries} from '../scripts/series.mjs';

const html=async url=>load(await readFile('dist'+url+(url.endsWith('/')?'index.html':''),'utf8'));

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
