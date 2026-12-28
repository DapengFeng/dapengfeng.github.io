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
      if(url==='/about/')assert.equal($(`#follow a[rel="me"][href="${href}"]`).length,1);
    }
    for (const href of ['/feed.xml','/feed-zh.xml','/feed-en.xml']) {
      if(url==='/about/')assert.equal($(`#follow a[href="${href}"]`).length,1);
      assert.equal($(`head link[rel="alternate"][href="${href}"]`).length,1);
    }
  }
});

test('the homepage presents just the latest four notes after the author and daily math', async () => {
  const $ = await page('/');
  assert.deepEqual($('.home-editorial > section').map((_,el)=>$(el).attr('class')).get(),
    ['home-math-stage','site-width recent-section']);
  assert.equal($('#work,.home-routes,#follow,a[href="#work"]').length,0);
  assert.deepEqual($('.hero-actions a').map((_,el)=>$(el).attr('href')).get(),['#recent','/blog/','/publications/']);
  const latest=JSON.parse(await read('/search-index.json')).filter(p=>p.kind==='article'&&!p.archiveOnly).slice(0,4);
  assert.deepEqual($('#recent .recent-notes > a').map((_,el)=>$(el).attr('href')).get(),latest.map(p=>p.url));
  for(const post of latest){
    const row=$(`#recent a[href="${post.url}"]`);
    assert.equal(row.find('time').attr('datetime'),post.date);
    assert.equal(row.find('h3 [data-lang=zh]').text(),post.title);
    assert.ok(Number(row.find('[data-reading-minutes]').attr('data-minutes-en'))>0);
    assert.ok(Number(row.find('[data-reading-minutes]').attr('data-minutes-zh'))>0);
  }
});

test('social artwork stays available for the three original essays', async () => {
  const {works}=JSON.parse(await readFile('content/editorial.json','utf8'));
  const covers=new Set([(await page('/'))('[property="og:image"]').attr('content')]);
  for(const {url,anchor} of works){
    const article=await page(url);
    assert.equal(article('#'+anchor).length,1,url);
    covers.add(article('[property="og:image"]').attr('content'));
  }
  assert.equal(covers.size,4);
  await access('dist/assets/content/profile/works.webp');
});

test('navigation and discovery omit the retired projects page', async () => {
  await assert.rejects(access('dist/projects/index.html'), {code:'ENOENT'});
  for (const url of ['/', '/about/', '/publications/']) {
    const $ = await page(url);
    assert.equal($('a[href^="/projects/"]').length,0);
  }
  const index = JSON.parse(await read('/search-index.json'));
  assert.ok(!index.some(entry=>entry.kind==='project' || entry.url.startsWith('/projects/')));
  assert.ok(!(await read('/sitemap.xml')).includes(site.url + '/projects/'));
});

test('benchmark source and results remain downloadable from the article', async () => {
  const $ = await page('/blog/parallel-libraries-dense-sparse.html');
  for (const file of ['source.zip','results.csv']) {
    const href = '/assets/content/parallel-libraries/' + file;
    assert.ok($(`a[href="${href}"]`).length);
    await access('dist' + href);
  }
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
