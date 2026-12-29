import {lstatSync, readFileSync} from 'node:fs';
import {join} from 'node:path';
import {load} from 'cheerio';
import {readingDemoSelector} from '../content.mjs';

const clean = text => text.replace(/[\s\p{Cc}]+/gu, ' ').trim();
const skip = 'script,style,nav,header,footer,aside,figure,figcaption,form,svg,canvas,template,[hidden],[aria-hidden="true"],[data-series-preview]';

// Drafts can lack a date, a translation or even their closing paragraph.
// This reader stays independent of the publication filter in content.mjs.
export function readManuscript(slug, directory = 'content/posts') {
  if (typeof slug !== 'string' || !/^[a-z0-9][a-z0-9_-]*$/.test(slug)) throw Error('Invalid manuscript slug');
  const file = join(directory, slug + '.html');
  if (!lstatSync(file).isFile()) throw Error('Expected a regular manuscript file');
  const html = readFileSync(file, 'utf8');
  const $ = load(html);
  const meta = JSON.parse($('#article-metadata').text() || '{}');
  const hasCode = $('pre').length > 0;
  const hasReadingDemos = $(readingDemoSelector).length > 0;
  const headings = [];
  $(skip).remove();
  $('h2,h3').each((_, el) => {
    const h = $(el);
    if (h.closest('[data-lang="en"]').length) return;
    const titleZh = h.find('[data-lang="zh"]').first().text() || h.attr('data-title-zh') || h.text();
    headings.push({level:Number(el.name[1]), titleZh:clean(titleZh)});
  });
  return {
    slug, draft: Boolean(meta.draft), series: meta.series,
    tags: meta.tags ?? $('meta[name="tags"]').attr('content')?.split(',') ?? [],
    category: meta.category || $('meta[name="category"]').attr('content'),
    title: meta.title || clean($('title').text().split('|')[0] || $('h1').first().text()) || slug,
    hasCode, hasReadingDemos, headings, html,
  };
}

function clip(text, limit, closing) {
  const chars = Array.from(text);
  if (chars.length <= limit) return text;
  const part = (closing ? chars.slice(-limit) : chars.slice(0,limit)).join('');
  const sentences = part.split(/(?<=[。！？]|[.!?](?=\s))/u);
  const whole = (closing ? sentences.slice(1) : sentences.slice(0,-1)).join('').trim();
  if (whole.length >= limit / 2) return whole;
  return closing ? '…' + part.replace(/^[a-z]+\s/iu,'') : part.replace(/\s+[a-z]+$/iu,'') + '…';
}

export function reviewPassages(post) {
  const $ = load(post.html || '');
  $(skip + ',pre,button,label,input,select,textarea,output,[role="button"],[data-citation],.controls,.fs-next').remove();
  // The source stores inline TeX in attributes until the site build renders it.
  $('p [data-math]').each((_, el) => $(el).text($(el).attr('data-math')));
  $('p br').replaceWith(' ');
  const lines = [];
  for (const [lang, name, limit] of [['zh','中文',72], ['en','英文',144]]) {
    const selector = `[data-lang="${lang}"]`;
    const paragraphs = [];
    $('p').each((_, el) => {
      const p = $(el);
      const scope = p.closest('[data-lang]');
      if (scope.length ? !scope.is(selector) : !p.find(selector).length) return;
      // A shared code term may sit between two pairs of translated spans.
      const prose = p.clone();
      prose.find('[data-lang]').not(selector).remove();
      const text = clean(prose.text());
      prose.find('code').remove();
      if (clean(prose.text())) paragraphs.push(text);
    });
    if (paragraphs.length) lines.push(name + '开头  ' + clip(paragraphs[0], limit, false));
    if (paragraphs.length > 1) lines.push(name + '收尾  ' + clip(paragraphs.at(-1), limit, true));
  }
  return lines;
}
