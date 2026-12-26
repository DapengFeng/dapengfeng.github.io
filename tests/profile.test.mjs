import test from 'node:test';
import assert from 'node:assert/strict';
import {readFile, access} from 'node:fs/promises';
import {load} from 'cheerio';
import {site} from '../scripts/config.mjs';

const read = url => readFile('dist' + url, 'utf8');
const page = async url => load(await read(url.endsWith('/') ? url + 'index.html' : url));

test('the author and subscription links match the public profile', async () => {
  for (const url of ['/', '/about/']) {
    const $ = await page(url);
    assert.equal($('h1 [data-lang="en"]').text(),site.author);
    assert.equal($('h1 [data-lang="zh"]').text(),site.authorZh);
    const person = JSON.parse($('script[type="application/ld+json"]').first().text())['@graph'].find(n => n['@type'] === 'Person');
    for (const href of [site.x,site.github,site.scholar]) {
      assert.ok(person.sameAs.includes(href));
      assert.equal($(`#follow a[rel="me"][href="${href}"]`).length,1);
    }
    for (const href of ['/feed.xml','/feed-zh.xml','/feed-en.xml']) {
      assert.equal($(`#follow a[href="${href}"]`).length,1);
      assert.equal($(`head link[rel="alternate"][href="${href}"]`).length,1);
    }
  }
});

test('each illustrated work opens the corresponding experiment', async () => {
  const $ = await page('/');
  assert.equal($('.hero-copy a[href="#work"]').length,1);
  const covers = new Set([$('[property="og:image"]').attr('content')]);
  const anchors = $('#work .work-experiment').toArray();
  assert.equal(anchors.length,3);
  for (const a of anchors) {
    const [url,id] = $(a).attr('href').split('#');
    assert.equal($(a).siblings('.work-main').attr('href'),url);
    const article = await page(url);
    assert.equal(article('#'+id).length,1,url);
    covers.add(article('[property="og:image"]').attr('content'));
  }
  assert.equal(covers.size,4);
  await access('dist/assets/content/profile/works.webp');
});

test('projects link to their paper, full repository and downloadable results', async () => {
  const $ = await page('/projects/');
  const index = JSON.parse(await read('/search-index.json')).filter(p=>p.kind==='project');
  assert.ok((await read('/sitemap.xml')).includes(site.url + '/projects/'));
  assert.equal(index.length,$('.project:not(.local-study)').length);
  assert.ok(index.length > 0);
  for (const p of index) {
    const id = p.url.split('#')[1], entry = $('#'+id);
    assert.equal(entry.find('h2 a').attr('href'),'/publications/'+id+'/');
    assert.match(entry.find('.project-links a').first().attr('href'),/^https:\/\/github\.com\/[^/]+\/[^/]+/);
    assert.equal((await page('/publications/'+id+'/'))('h1').length,1);
  }
  assert.equal($('#benchmark a[download]').length,2);
  for (const a of $('#benchmark a[download]').toArray()) await access('dist'+$(a).attr('href'));
});

test('RSS languages share canonical IDs and use the article title in the selected language', async () => {
  const posts = JSON.parse(await read('/search-index.json')).filter(p=>p.kind==='article');
  for (const lang of ['en','zh','both']) {
    const $ = load(await read(lang==='both'?'/feed.xml':'/feed-'+lang+'.xml'),{xml:true});
    assert.equal($('channel > item').length,posts.length);
    $('item').each((i,el)=>{
      const item=$(el), post=posts[i];
      assert.equal(item.find('guid').text(),site.url+post.url);
      assert.equal(item.find('link').text(),site.url+post.url);
      const title=item.find('title').text();
      if (lang==='both') assert.ok(title.includes(post.title)&&title.includes(post.titleEn));
      else assert.equal(title,lang==='zh'?post.title:post.titleEn);
    });
  }
});
