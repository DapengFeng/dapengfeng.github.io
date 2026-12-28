import {featuredArt} from './illustrations.mjs';
import {pair} from './i18n.mjs';
import {site, escape as e} from './config.mjs';
import {editorial} from './editorial-views.mjs';

const text = item => pair(item.en,item.zh);
const byName = () => pair(site.author,site.authorZh);
export const profileStyles='<link rel="stylesheet" href="/assets/profile.css">';

// One cut-out F for the tab icon, site navigation and social cards.
export const seal = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64" fill="none">
 <rect x="1" y="1" width="62" height="62" rx="10" fill="#b6e99b"/>
 <path d="M11 51V14Q11 11 14 11H53V22H23V53M24 32H46V42H35V53" stroke="#112218" stroke-linejoin="round" stroke-width="5"/>
 <path d="M46 53H53V46" stroke="#112218" stroke-width="5"/>
</svg>`;

export function identity() {
  return `<div class="hero-copy">
    <div class="overline home-overline">${text(editorial.about.role)}</div>
    <h1 id="home-title">${byName()}</h1>
    <nav class="profile-links hero-actions" aria-label="Work / 作品">
      <a href="#work">${pair('Selected work','代表作')}</a>
      <a href="/publications/">${pair('Research','研究论文')}</a>
      <a class="lime-button" href="#recent">${pair('Latest writing','最近更新')}</a>
    </nav>
  </div>
  <div class="hero-profile">
    <div class="home-intro"><p class="home-intro-name">${text(editorial.mission.title)}</p><p class="hero-description">${text(editorial.mission.summary)}</p></div>
  </div>`;
}

export function selectedWork() {
  return `<section class="site-width profile-work" id="work" aria-labelledby="work-title">
    <div class="section-heading"><h2 id="work-title">${pair('Selected work','代表作')}</h2></div>
    <div class="work-list">${editorial.works.map((work,i)=>`<article class="work">
      <a href="${work.url}" class="work-main">
        <img class="work-art" src="${featuredArt(i)}" alt="" width="724" height="724" loading="lazy" decoding="async">
        <span class="work-kind">${text(work.type)}</span>
        <h3>${text(work.title)}</h3>
        <p>${text(work.text)}</p>
      </a>
      <a class="work-experiment" href="${work.url}#${work.anchor}">${text(work.action)}</a>
    </article>`).join('')}</div>
  </section>`;
}

export function channels() {
  return `<section id="follow" class="site-width profile-follow" aria-labelledby="follow-title">
    <div><h2 id="follow-title">${pair('Stay in touch','保持联系')}</h2>
    <p>${pair('Follow my work or subscribe to new essays in your reader.','关注研究进展，或在阅读器里订阅新文章。')}</p></div>
    <div class="follow-list">
      <div><a rel="me" href="${e(site.x)}">X · @dp_feng</a><a rel="me" href="${e(site.github)}">GitHub</a><a rel="me" href="${e(site.scholar)}">Google Scholar</a></div>
      <div><span>RSS</span><a href="/feed-zh.xml" lang="zh-CN">中文</a><a href="/feed-en.xml" lang="en">English</a><a href="/feed.xml">${pair('Bilingual','双语')}</a></div>
    </div>
  </section>`;
}

export function aboutPage() {
  const {role,mission,approach,observation}=editorial.about;
  const privacy=process.env.READING_WORKER_SUBDOMAIN?.trim()?`
    <section class="site-width profile-letter" id="reading-privacy">
      <h2>${pair('Reading privacy','阅读与隐私')}</h2>
      <div>
        <p>${pair('I use Cloudflare to count returning browsers and estimate time spent reading. Your browser remembers the last visit date. The counter uses separate temporary codes for visits and articles. It saves neither IP addresses nor what you type.','我通过 Cloudflare 统计回访和阅读时长。浏览器会记住上次来访的日期。回访和文章计时各用独立的临时编号，阅读统计库不保存 IP 地址或输入内容。')}</p>
        <p>${pair('The reports are private. Enable Global Privacy Control or Do Not Track in your browser to opt out.','报表不公开。你可以在浏览器中开启“全球隐私控制”（GPC）或“请勿跟踪”（DNT）退出统计。')}</p>
      </div>
    </section>`:'';
  return `<main id="main" class="profile-page">
    <div class="site-width about-grid">
      <div>
        <div class="profile-eyebrow">${text(role)}</div>
        <h1>${byName()}</h1>
        <p class="profile-bio">${text(editorial.mission.summary)}</p>
        <nav class="profile-links" aria-label="Research / 研究">
          <a href="/publications/">${pair('Publications','研究论文')}</a>
          <a href="#follow">${pair('Contact','联系与订阅')}</a>
        </nav>
      </div>
      <figure>
        <img src="/assets/content/chaoshan/red-lighthouse-1600.webp" srcset="/assets/content/chaoshan/red-lighthouse-640.webp 640w, /assets/content/chaoshan/red-lighthouse-1600.webp 1600w" sizes="(max-width: 800px) 100vw, 48vw" width="1600" height="1200" alt="Nan’ao Bridge and a red lighthouse / 南澳大桥与红灯塔" data-alt-en="Nan’ao Bridge and a red lighthouse" data-alt-zh="南澳大桥与红灯塔">
        <figcaption><a href="/blog/chaoshan-streets-and-sea.html">${pair('Nan’ao Island · Travel journal','南澳岛 · 潮汕游记')}</a></figcaption>
      </figure>
    </div>
    <section class="site-width profile-letter">
      <h2>${text(editorial.mission.title)}</h2>
      <div><p>${text(mission)}</p><p>${text(approach)}</p><p>${text(observation)}</p>
      <p>${pair('In these pages I try to leave enough of the trail for you to check a result, question a choice or see a familiar place differently.','我想把这些过程也写下来。你可以复算一个结果，质疑一次选择，也可以跟我一起，再看一眼某个熟悉的地方。')}</p></div>
    </section>
    ${channels()}
    ${privacy}
  </main>`;
}
