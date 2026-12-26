import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { load } from 'cheerio';
import { site } from '../scripts/config.mjs';

const papers = JSON.parse(await readFile('content/publications.json', 'utf8'));
const $ = load(await readFile('dist/publications/index.html', 'utf8'));
const canonical = site.url + '/publications/';
const links = scope => scope.find('a[href]').toArray().map(node => new URL($(node).attr('href'), canonical));
const normalize = text => text.replace(/\s+/g, ' ').trim();
const articleFor = id => $('main article').filter((_, node) => $(node).attr('id') === id);

test('publications has its own indexed page and links to the author’s Scholar profile', async () => {
  assert.equal($('meta[http-equiv="refresh"]').length, 0);
  assert.equal($('link[rel="canonical"]').attr('href'), canonical);
  assert.doesNotMatch($('meta[name="robots"]').attr('content') || '', /noindex/i);
  const sitemap = load(await readFile('dist/sitemap.xml', 'utf8'), { xmlMode: true });
  assert.equal(sitemap('loc').filter((_, node) => sitemap(node).text() === canonical).length, 1);
  const urls = links($('main'));
  assert.ok(urls.some(url => url.origin === 'https://scholar.google.com' && url.pathname === '/citations'
    && url.searchParams.get('user') === 'NLzJTWMAAAAJ' && url.searchParams.get('sortby') === 'pubdate'));
  assert.ok(urls.some(url => url.href === canonical + 'publications.bib'));
});

test('each formal publication since 2021 has one static entry, DOI and searchable detail page', async () => {
  assert.ok(papers.length);
  const ids = papers.map(paper => paper.id);
  assert.equal(new Set(ids).size, papers.length);
  assert.equal(new Set(papers.map(paper => paper.doi.toLowerCase())).size, papers.length);
  assert.deepEqual($('main article').toArray().map(node => $(node).attr('id')).sort(), [...ids].sort());
  const index = JSON.parse(await readFile('dist/search-index.json', 'utf8'));
  const destinations = index.filter(record => record.kind === 'publication').map(record => record.url);
  assert.deepEqual(destinations.sort(), ids.map(id => '/publications/' + id + '/').sort());

  for (const { id, year, title, doi, authors, type, venue } of papers) {
    assert.ok(id && title.trim() && venue.trim(), id);
    assert.ok(Number.isInteger(Number(year)) && year >= 2021, id);
    assert.ok(['journal', 'conference'].includes(type), id);
    assert.ok(authors.includes(site.author), id);
    assert.match(doi, /^10\.\d{4,9}\/\S+$/, id);
    assert.doesNotMatch(doi, /^10\.48550\/arxiv\./i, id);
    const article = articleFor(id).clone();
    article.find('pre, script, template').remove();
    const visible = normalize(article.text());
    assert.ok(visible.includes(normalize(title)), id);
    assert.ok(visible.includes(site.author), id);
    assert.ok(links(article).some(url => url.origin === 'https://doi.org'
      && decodeURIComponent(url.pathname.slice(1)).toLowerCase() === doi.toLowerCase()), id);
  }
});

test('each paper has an indexed bilingual reader with three focusable diagram layers', async () => {
  const sitemap = load(await readFile('dist/sitemap.xml', 'utf8'), {xmlMode:true});
  for (const {id, doi} of papers) {
    const url = canonical + id + '/';
    const reader = load(await readFile('dist/publications/'+id+'/index.html','utf8'));
    assert.equal(reader('link[rel="canonical"]').attr('href'), url);
    assert.equal(sitemap('loc').filter((_, el) => sitemap(el).text() === url).length, 1);
    assert.ok(articleFor(id).find('h3 a[href="/publications/'+id+'/"]').length);
    assert.ok(reader('main a[href="https://doi.org/'+doi+'"]').length);
    assert.equal(reader('main [data-layer]').length, 3);
    for (const key of ['0','1','2']) {
      assert.equal(reader('[data-layer="'+key+'"]').length, 1);
      assert.equal(reader('.pub-marker[data-step="'+key+'"]').length, 1);
      for (const lang of ['en','zh']) {
        assert.ok(reader('[data-section="'+key+'"] p [data-lang="'+lang+'"]').text().trim());
      }
    }
  }
});

test('each reading note separates its proposed test from published results and credits the note author', async () => {
  for (const {id} of papers) {
    const path = '/publications/'+id+'/';
    const reader = load(await readFile('dist'+path+'index.html','utf8'));
    assert.equal(articleFor(id).find(`a[href="${path}#experiment"]`).length, 1, id);
    assert.equal(reader('main .pub-evidence ~ #experiment').length, 1, id);
    assert.equal(reader('#experiment ~ #citation').length, 1, id);
    assert.equal(reader('.pub-reader-head a[href="#experiment"]').length, 1, id);
    assert.equal(reader('main .author-colophon a[href="/about/"]').length, 1, id);
    for (const lang of ['en','zh']) {
      const pair = `[data-lang="${lang}"]`;
      assert.ok(reader('.pub-guide '+pair).text().includes(lang==='en'?site.author:site.authorZh), id);
      assert.ok(reader('#experiment h2 '+pair).text().trim(), id);
      const parts = reader('#experiment dd '+pair);
      assert.equal(parts.length, 2, id);
      for (const part of parts) assert.ok(reader(part).text().trim(), id);
    }
  }
});

test('downloadable BibTeX matches the citations shown on the page', async () => {
  const bib = await readFile('dist/publications/publications.bib', 'utf8');
  const entries = bib.trim().split(/\n(?=@\w+\s*\{)/).map(normalize);
  const citations = papers.map(({ id, type, doi, year }) => {
    const block = articleFor(id).find('details pre');
    assert.equal(block.length, 1, id);
    const citation = normalize(block.text());
    assert.match(citation, type === 'journal' ? /^@article\s*\{/i : /^@inproceedings\s*\{/i, id);
    assert.ok(citation.toLowerCase().includes(doi.toLowerCase()), id);
    assert.equal(citation.match(/\byear\s*=\s*[{"]?(\d{4})/i)?.[1], String(year), id);
    return citation;
  });
  assert.deepEqual(entries.sort(), citations.sort());
});
