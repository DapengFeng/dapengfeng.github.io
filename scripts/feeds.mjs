import {site, categories, escape as e} from './config.mjs';

export function renderFeed(posts, mode) {
  const pick = (en, zh) => mode === 'en' ? en : mode === 'zh' ? zh : en === zh ? en : en + ' / ' + zh;
  const title = pick(site.author + ' · Knowledge Lab', site.authorZh + ' · 知识实验室');
  const description = pick(site.descriptionEn, site.description);
  const language = mode === 'both' ? '' : `<language>${mode === 'zh' ? 'zh-CN' : 'en'}</language>`;
  const items = posts.map(p => {
    const url = e(site.url + p.url);
    const date = new Date(p.date + 'T12:00:00+08:00').toUTCString();
    const category = categories.find(c => c.id === p.category);
    return `<item>
<title>${e(pick(p.titleEn || p.title, p.title))}</title>
<link>${url}</link><guid isPermaLink="true">${url}</guid><pubDate>${date}</pubDate>
<description>${e(pick(p.descriptionEn || p.description, p.description))}</description>
<category>${e(category ? pick(category.en, category.name) : p.category)}</category>
</item>`;
  }).join('\n');
  return `<?xml version="1.0" encoding="UTF-8"?>
<rss version="2.0"><channel>
<title>${e(title)}</title><link>${site.url}</link><description>${e(description)}</description>${language}
${items}
</channel></rss>`;
}
