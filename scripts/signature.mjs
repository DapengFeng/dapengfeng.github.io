import {site, escape as e} from './config.mjs';
import {pair} from './i18n.mjs';

export function signature() {
  return `<aside class="author-colophon" aria-label="Author / 作者">
    <a class="colophon-name" href="/about/">
      <img alt="" width="38" height="38" src="/assets/favicon.svg">
      <span>${pair(site.author,site.authorZh)}</span>
    </a>
    <div class="colophon-links">
      <a href="/publications/">${pair('Research','我的研究')}</a>
      <a href="/about/#follow">${pair('Subscribe','订阅新文章')}</a>
      <a rel="me" href="${e(site.x)}">X · @${e(new URL(site.x).pathname.slice(1))}</a>
    </div>
  </aside>`;
}
