import {pair} from './i18n.mjs';
import {site, escape as e} from './config.mjs';
import {editorial} from './editorial-views.mjs';
import {drawPaper} from './publication-figures.mjs';
import {papers} from './publications.mjs';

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
    <nav class="profile-links" aria-label="Work / 作品">
      <a href="#work">${pair('Selected work','代表作')}</a>
      <a href="/publications/">${pair('Research','研究论文')}</a>
      <a href="/projects/">${pair('Projects','开源项目')}</a>
    </nav>
  </div>
  <div class="hero-profile">
    <div class="home-intro"><p class="home-intro-name">${text(editorial.mission.title)}</p><p class="hero-description">${text(editorial.mission.summary)}</p></div>
    <div class="hero-actions">
      <a class="lime-button" href="#recent">${pair('Latest writing','最近更新')}</a>
      <a class="quiet-link" href="/about/">${pair('About me','关于我')}</a>
    </div>
  </div>`;
}

export function selectedWork() {
  return `<section class="site-width profile-work" id="work" aria-labelledby="work-title">
    <div class="section-heading"><h2 id="work-title">${pair('Selected work','代表作')}</h2>
    <a href="/projects/" class="quiet-link">${pair('Project library','项目与数据')}</a></div>
    <div class="work-list">${editorial.works.map((work,i)=>`<article class="work">
      <a href="${work.url}" class="work-main">
        <span class="work-art" aria-hidden="true" style="--offset:${50*i}%"></span>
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
  return `<main id="main" class="profile-page">
    <div class="site-width about-grid">
      <div>
        <div class="profile-eyebrow">${text(role)}</div>
        <h1>${byName()}</h1>
        <p class="profile-bio">${text(editorial.mission.summary)}</p>
        <nav class="profile-links" aria-label="Research / 研究">
          <a href="/publications/">${pair('Publications','研究论文')}</a>
          <a href="/projects/">${pair('Projects','项目与数据')}</a>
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
  </main>`;
}

const resources = [
  ['cartgs','3DGS · SLAM','Explore how a real-time mapper distributes its work across Gaussians and keyframes. The implementation and experiment settings accompany the paper.','实时建图时，哪些关键帧值得多算一次？对照论文读源码，查看高斯点和关键帧的更新策略。'],
  ['s3e','Multi-robot SLAM','Replay synchronized observations from three robots. Compare trajectories with and without inter-robot ranging on the same route.','回放三台机器人在同一路线上采集的多传感器数据，比较加入机器人间测距信息前后的定位轨迹。'],
  ['geode','LiDAR · IMU','Compare localization across seven kinds of environments where geometry alone can leave parts of the motion ambiguous.','利用七类场景的激光雷达数据，比较不同定位方法在几何约束不足时的表现。'],
  ['colrio','ROS 2 · UWB','Study how a central estimator combines local odometry and distances between robots into a shared trajectory estimate.','从单车里程计出发，查看中央服务器怎样利用机器人之间的测距结果，联合优化多条轨迹。'],
];
export const projects=resources.map(([id,tool,en,zh])=>{
  const paper=papers.find(p=>p.id===id);
  if(!paper?.repository)throw Error('Missing repository for '+id);
  return {...paper,tool,en,zh};
});
function project(p) {
  const repo=new URL(p.repository).pathname.slice(1);
  return `<article class="project" id="${p.id}">
    <a class="project-art" href="/publications/${p.id}/" aria-label="${e(p.name)}">${drawPaper(p.id)}</a>
    <div>
      <div class="project-meta">${p.topic==='datasets'?pair('Dataset','数据集'):pair('Software','研究代码')}<span>${e(p.tool)}</span></div>
      <h2><a href="/publications/${p.id}/">${e(p.name)}</a></h2>
      <p>${pair(p.en,p.zh)}</p>
      <div class="project-links"><a href="${e(p.repository)}">GitHub · ${e(repo)}</a>
        ${p.project?`<a href="${e(p.project)}">${pair('Project site','项目主页')}</a>`:''}
        <a href="/publications/${p.id}/">${pair('Visual guide','论文图解')}</a>
      </div>
    </div>
  </article>`;
}
export function projectsPage() {
  const lab=editorial.works.find(work=>work.anchor==='schedule-comparison');
  return `<main id="main" class="site-width profile-page projects-page">
    <header><div class="profile-eyebrow">${byName()}</div>
      <h1>${pair('Projects & data','项目与数据')}</h1>
      <p class="profile-bio">${pair('Code and datasets from research I co-authored, plus the source and results behind my engineering tests.','从机器人定位与建图到并行计算，查阅我参与的研究论文，下载源码、数据集和实测结果。')}</p>
      <nav class="profile-links" aria-label="Projects / 项目">${projects.map(p=>`<a href="#${p.id}">${p.name}</a>`).join('')}<a href="#benchmark">${pair('Benchmark','并行压测')}</a></nav>
    </header>
    <div class="project-grid">
      ${projects.map(project).join('')}
      <article class="project local-study" id="benchmark">
        <a href="${lab.url}" aria-label="Benchmark / 并行压测" class="work-art" style="--offset:100%"></a>
        <div><div class="project-meta">${pair('Reproducible study','可复现实验')}<span>C++ · Rust · Python</span></div>
          <h2><a href="${lab.url}">${text(lab.title)}</a></h2>
          <p>${pair('Compare runtime and memory for dense and sparse matrix operations. Download the source and CSV results to rerun the workloads on your own machine.','比较稠密与稀疏矩阵运算的耗时和内存占用。下载源码和原始结果，在自己的机器上复跑相同负载。')}</p>
          <div class="project-links"><a href="${lab.url}#${lab.anchor}">${text(lab.action)}</a>
          <a download href="/assets/content/parallel-libraries/source.zip">${pair('Source · ZIP','源码 · ZIP')}</a><a download href="/assets/content/parallel-libraries/results.csv">${pair('Results · CSV','数据 · CSV')}</a></div>
        </div>
      </article>
    </div>
  </main>`;
}
