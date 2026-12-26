# Articles and learning series / 文章与学习专题

[Documentation index / 文档索引](../README.md) · [Website mission / 网站使命](../../README.md)

## Publish an HTML article / 发布 HTML 文章

1. Copy `examples/article.html` to `content/posts/your-slug.html`. This is the single article directory, including imported visual essays. Subdirectories are supported; article filenames must be unique across the site. Published URLs remain `/blog/your-slug.html`.

   把 `examples/article.html` 复制到 `content/posts/your-slug.html`。所有文章（包括导入的交互长文）统一放在这里。支持子目录，文章文件名必须全站唯一。发布链接仍为 `/blog/your-slug.html`。

2. Set the title, article summary, card description, category, tags, and date. Use `YYYY-MM-DD` for `date`, recording the first push or sharing date. Keep it unchanged on later edits; add `updated` to record an update date.

   填写标题、正文摘要、卡片简介、分类、标签与日期。`date` 使用 `YYYY-MM-DD`，记录首次推送或分享日期；后续编辑保留该日期，如需注明更新则添加 `updated`。

3. Write both languages directly in the same HTML: English first with `data-lang="en"`, immediately followed by Chinese with `data-lang="zh"`. Use `class="parallel-text"` on paired headings or paragraphs, as in the example below. Equations, code, SVG, Canvas, and experiments can sit outside language markers to be shared.

   直接在同一个 HTML 中写两种语言：英文使用 `data-lang="en"`，紧接的中文使用 `data-lang="zh"`。配对的标题或段落使用 `class="parallel-text"`，具体写法见下方示例。公式、代码、SVG、Canvas 与实验可放在语言标记之外，由两种语言共用。

4. Build locally or push to the main branch. New articles automatically appear in the notebook, categories, timeline, search, RSS, and sitemap. Headings `h2` and `h3` receive anchors automatically; `h2` headings also populate the reading contents.

   在本地构建或推送到主分支。新文章会自动进入知识库、分类、时间线、搜索、RSS 与站点地图。`h2` 和 `h3` 自动获得锚点，`h2` 同时进入阅读目录。

Keep published slugs and URLs stable when editing a title. They identify [discussion threads](../operations/discussions.md) and [shared article links](../operations/sharing.md); a URL migration needs an explicit redirect and a review of those associations.

修改标题时保留已发布的 slug 与 URL。它们关联[讨论话题](../operations/discussions.md)和[文章分享链接](../operations/sharing.md)；迁移 URL 时应明确配置跳转，并检查这些关联。

Place complete metadata in `<script type="application/json" id="article-metadata">`. The builder also accepts `title`, `meta[name=description]`, `meta[name=category]`, and `meta[name=article:published_time]`. All metadata lives in the article itself; no separate catalog or translation files are needed. Missing required metadata, invalid dates, or a missing language stop the build.

完整元信息写在 `<script type="application/json" id="article-metadata">` 中。构建器也支持 `title`、`meta[name=description]`、`meta[name=category]` 和 `meta[name=article:published_time]`。所有元信息都放在文章自身，无需单独的目录配置或译文文件。必填元信息缺失、日期无效或缺少一种语言都会阻止构建。

Use `cardDescriptionEn` and `cardDescription` for the short English and Chinese introductions in article listings. Keep the fuller `descriptionEn` and `description` for the article opening and metadata; a missing card description falls back to that summary. Follow the [writing guide](writing.md#decide-what-the-reader-will-gain--先想清读者能得到什么) for each field's purpose and examples.

`cardDescriptionEn` 与 `cardDescription` 用于文章列表中的英文与中文短简介。正文开头和页面元信息使用较完整的 `descriptionEn` 与 `description`；未填写卡片简介时回退到正文摘要。各处文字的职责与示例见[写作指南](writing.md#decide-what-the-reader-will-gain--先想清读者能得到什么)。

```html
<h2 class="parallel-text">
  <span lang="en" data-lang="en">The idea</span>
  <span lang="zh-CN" data-lang="zh">核心思路</span>
</h2>
<p class="parallel-text">
  <span lang="en" data-lang="en">English explanation.</span>
  <span lang="zh-CN" data-lang="zh">对应的中文解释。</span>
</p>
<div data-math="y = Ax"></div>
```

| Category ID<br>分类 ID | Category<br>分类 |
| --- | --- |
| `math` | Mathematics & Algorithms<br>数学与算法 |
| `physics` | Physics & Models<br>物理与模型 |
| `systems` | Systems & Performance<br>系统与性能 |
| `benchmark` | Benchmarks<br>基准测试 |
| `biology` | Life & Neuroscience<br>生命与神经科学 |
| `finance` | Finance & Decisions<br>金融与决策 |
| `travel` | Travel & Observation<br>旅行与观察 |

The `finance` category groups financial-statement reading, market mechanisms, quantitative research and investment economics. Classify by the reader’s main question; using code does not by itself make a financial article a systems article. The homepage includes a fixed reading route to `reading-financial-statements`, alongside the existing PyTorch, mathematics and travel routes.

`finance` 归集财报阅读、市场机制、量化研究与投资经济性。按读者的主要问题归类，使用代码不意味着金融文章应归为系统文章。首页在原有 PyTorch、数学与旅行路径之外，增加了指向 `reading-financial-statements` 的固定财报阅读入口。

`draft: true` hides a draft. `archiveOnly: true` includes an article in the archive and search, but excludes it from the homepage, notebook and category listings. A numeric `featured` is a secondary ordering key for articles with the same publication date. See [recommendation behavior](#recommendation-behavior--推荐的实际行为) below for the current reading entry points. Choose `spike`, `rust`, `gpu`, `matrix`, `math`, `wave`, `benchmark`, or `vision` for `art` for the fallback SVG on cards.

`draft: true` 隐藏草稿。`archiveOnly: true` 让文章进入归档与搜索，不进入首页、知识库和分类列表。数字形式的 `featured` 是同一发布日期文章的次级排序依据。现有阅读入口的取文逻辑见下方[推荐规则](#recommendation-behavior--推荐的实际行为)。`art` 可选 `spike`、`rust`、`gpu`、`matrix`、`math`、`wave`、`benchmark` 或 `vision`，用于生成备用的 SVG 卡片插图。

### Article covers / 文章题图

The [artwork map](../development/illustrations.md) takes precedence over an article’s `cover`. To make the cover a reading shortcut, add an entry for the slug in [reading-links.json](../../content/reading-links.json). Use an existing shared heading ID for `anchor`, without a hash. In `en` and `zh`, name the exercise, comparison or scene the reader will reach. Confirm the target is visible in both languages and update it when moving the section.

文章优先使用[题图映射](../development/illustrations.md)里的插图，其次使用文章的 `cover`。要让读者点图直达例子，在 [reading-links.json](../../content/reading-links.json) 中按文章标识添加条目。`anchor` 填中英文共用的标题 ID，省略井号。`en` 和 `zh` 写清读者将看到的练习、比较或场景。调整章节时同步核对目标在两种语言下都能显示。

## Learning series / 学习专题

To add an article to a learning series, include an optional `series` object in its article metadata. Use the same `id`, `titleEn`, and `title` across installments and a unique positive `part` number. The build generates `/series/<id>/`, lists it in the notebook, adds it to the sitemap, and connects published installments with previous/next navigation. The homepage does not automatically list every new series; review its reading routes separately in `scripts/templates.mjs`. Drafts are excluded; planned articles should remain plain text until published. Duplicate part numbers and inconsistent series titles fail the build.

若要把文章加入学习专题，在元信息中填写可选的 `series` 对象。各期使用相同的 `id`、`titleEn` 和 `title`，并填写不重复的正整数 `part`。构建自动生成 `/series/<id>/`，在知识库添加入口、写入站点地图，并为已发布文章生成前后期导航。首页不会自动列出所有新增专题，需要另行核对 `scripts/templates.mjs` 中的阅读路径。草稿不计入；未发布规划应保留为普通文字。期数重复或专题名称不一致会阻止构建。

```json
{
  "series": {
    "id": "pytorch-internals",
    "titleEn": "Inside PyTorch",
    "title": "PyTorch 源码之旅",
    "part": 2
  }
}
```

Every installment automatically includes the same compact, collapsible series contents after its body, before related reading, with publication dates and the current installment highlighted. No preview markup is required. To list future parts, declare `series.roadmap` once in any installment’s metadata, for example `[{"part":3,"titleEn":"Operator dispatch","title":"算子调度"}]`. All installments share that plan; published metadata takes precedence as each part appears. New published parts are always added automatically.

每一期正文之后、相关阅读之前都会自动出现同一份紧凑、可折叠的专题目录，显示发布日期并突出当前期，无需添加预览标记。若需列出后续规划，在任一期元信息的 `series.roadmap` 中声明一次即可，例如 `[{"part":3,"titleEn":"Operator dispatch","title":"算子调度"}]`。各期共用这份规划；对应章节发布后，自动采用实际文章标题与日期。新增的已发布章节始终自动加入。

The series landing page lists published installments first, followed by a compact “Planned installments” list when the roadmap contains unpublished parts. Planned entries have no links or dates and disappear from that list as their parts are published. Optional `descriptionEn` and `description` fields add a short question or explanation to a planned entry on the landing page; provide both nonempty languages together. Repeated declarations of a part must agree on its titles and any supplied descriptions. The article-footer directory stays compact and shows only titles and publication status. Generic series metadata describes ordered reading without promising source-code coverage or executable examples.

专题首页先列出已发布文章；若规划中还有未发布期数，再显示紧凑的“后续规划”。规划条目没有链接或日期，对应期数发布后会自动从这份列表移除。可选的 `descriptionEn` 与 `description` 字段为首页中的规划条目补充简短问题或说明，两种语言须同时填写且非空。同一期的重复声明，其标题及已提供的说明须保持一致。文章末尾的专题目录仍保持紧凑，只显示标题与发布状态。通用专题元信息只说明按期阅读，不承诺每个专题都包含源码讲解或可运行示例。

An optional `<div data-series-preview>` can embed the list elsewhere; set its attribute to a series ID to reference another series. Child entries with `data-series-part` and bilingual titles can add local planned topics. Avoid duplicating the automatically generated directory in ordinary installments.

如需在其他位置引用，可选用 `<div data-series-preview>`，属性值可指定其他专题 ID。带 `data-series-part` 与双语标题的子元素可补充局部规划。普通专题文章无需再重复插入自动生成的目录。

The series landing page can add an editorial reading guide from `content/editorial.json`. Each entry in `series` names an existing series `id`, gives bilingual `audience`, `prerequisites`, and `outcomes`, and lists short `paths` with a stable `id`, bilingual `title` and `description`, and published `parts` numbers. These guides organize already published material; they must not imply an unimplemented course, tool, or credential. The homepage’s fixed PyTorch reading route selects `pytorch-internals` by ID, so adding another series does not change that destination.

专题首页可从 `content/editorial.json` 补充阅读指引。`series` 中的条目指定已有专题 `id`，以双语填写 `audience`（适合谁）、`prerequisites`（先修知识）和 `outcomes`（读后能理解什么）；`paths` 使用稳定的 `id`、双语 `title` 和 `description`，以及已发布的 `parts` 期数。指引用于组织现有内容，不应暗示尚未完成的课程、工具或作者资历。首页固定的 PyTorch 阅读路径按 `pytorch-internals` 标识选择专题，新增其他专题不会改变这个入口的目标。

Series search records inherit tags from their published installments. A series whose published articles share one category uses that category; mixed-topic series use `series`. Do not assign another series' subject tags to a new series.

专题搜索条目从已发布各期汇总标签。各期同属一个分类时采用该分类，跨分类专题使用 `series`；新增专题不沿用其他专题的主题标签。

The financial-statements series begins with seven foundation lessons: connected statements, sustainable owner cash, capital returns, incentives, liquidity, value versus price, and an annual-report research memo. Parts 8–12 apply the method to CPIC, New China Life, Ping An, China Life and PICC; part 13 compares those insurers through time and across companies. Its filename prefixes match `series.part`: part 4 is `financial-statements-04-management-incentives.html`, and part 7 is `financial-statements-07-annual-report-practice.html`. Internal links use these names. At the author’s explicit request, the superseded financial-series addresses have no redirects. Each lesson pairs a central idea with a real case and an explained exercise. The insurance cases use 2024–2025 annual disclosures and separately matched January–September 2025/2026 results, with a fixed information cut-off of 31 October 2026. Preserve consolidation scope, restated comparatives, units and investment-yield annualization when updating the cases. The downloadable profit ledger lives in `content/assets/financial-statements/insurance-2024-2026.json`; update its sources and the matching comparison tables together.

财报专题前七期为基础篇：三表连接、可持续所有者现金、资本回报、激励、流动性、价值与价格、年报研究笔记。第 8—12 期分别研究中国太保、新华保险、中国平安、中国人寿和中国人保，第 13 期进行纵向与横向比较。文件名前缀与 `series.part` 一致：第四期为 `financial-statements-04-management-incentives.html`，第七期为 `financial-statements-07-annual-report-practice.html`，站内链接统一使用这些名称。按作者明确要求，不为本次财报专题替换掉的旧地址保留重定向。每期围绕一个核心知识点配合真实案例与练习解析。保险案例采用 2024、2025 全年披露，并单独比较 2025、2026 年前三季度，资料截止日固定为 2026 年 10 月 31 日。更新时保留合并范围、重述比较数、单位与投资收益率年化口径。可下载的归母利润底表位于 `content/assets/financial-statements/insurance-2024-2026.json`，需与对比表及来源同步修改。

## Site copy and reading entry points / 站点文案与阅读入口

The bilingual mission, About text, selected works, series guides and related reading live in `content/editorial.json`. The homepage, profile and projects use `scripts/profile.mjs` and `scripts/templates.mjs`. Keep public profiles in `scripts/config.mjs` consistent with the author information in `scripts/seo.mjs`. See the [writing guide](writing.md) for the site's mission.

`content/editorial.json` 保存双语使命、关于页文案、代表作、专题指引和相关阅读。`scripts/profile.mjs` 与 `scripts/templates.mjs` 组织首页、关于页和项目页。保持 `scripts/config.mjs` 中的公开主页与 `scripts/seo.mjs` 中的作者信息一致。站点使命见[写作指南](writing.md)。

### Recommendation behavior / 推荐的实际行为

These lists are generated at build time. They do not vary by visitor or require analytics.

以下列表在构建时生成，不按访客个人变化，也不依赖统计服务。

| Entry point / 入口 | Selection / 取文逻辑 | Source / 修改位置 |
| --- | --- | --- |
| Homepage “Selected work” / 首页“代表作” | Three hand-picked works in illustration order. Each links to the whole work and to an experiment by its stable section ID. Check the artwork and both links together when replacing a work.<br>按插图顺序人工选定三件作品。每件作品链接到全文和实验所在的小节，更换时一起核对插图、全文链接与小节锚点。 | `works` in `content/editorial.json`, `selectedWork()` in `scripts/profile.mjs` |
| Projects and data / 项目与数据 | Curated paper IDs reuse repository and project URLs from the publication record. The benchmark also links to downloadable data and code.<br>按论文 ID 关联原始仓库和项目主页，工程实测另附数据与源码下载。 | `scripts/profile.mjs`, `content/publications.json` |
| Homepage “Recent notes” / 首页“最近更新” | Up to four visible articles ordered by publication `date`. An `updated` value does not move an article to the front.<br>按发布 `date` 排序，取最多四篇；`updated` 不改变排序。 | `scripts/content.mjs`, `home()` in `scripts/templates.mjs` |
| Article “Read next” / 文末“接着读” | Curated directed links first, then relevant automatic matches, up to three distinct articles.<br>人工指定的有向联系优先，再用自动相关结果补充，最多三篇且不重复。 | `content/editorial.json` → `related`; [related-reading rules / 相关阅读规则](#related-reading--相关阅读) |
| Daily-math further reading / 每日数学延伸阅读 | Optional explicit links for that topic, preserved on its dated page.<br>按知识点填写可选的明确链接，日期页面保留对应关系。 | `content/daily-math/topics.json` → `related`; [daily mathematics / 每日数学](daily-mathematics.md) |

### Related reading / 相关阅读

For a deliberate connection between articles, add a directed entry to `content/editorial.json` → `related`: `source` and `target` are article slugs; `reason` contains `en` and `zh`. Explain the conceptual step, not a generic “read more”. Keep each connection relevant to the source article and avoid self-links or duplicate targets.

要指定明确的跨文联系，在 `content/editorial.json` 的 `related` 数组中添加有方向的条目：`source` 和 `target` 填文章 slug，`reason` 含 `en` 与 `zh`。理由要说明知识如何衔接，避免泛泛地写“了解更多”。每条联系应贴合原文章，不指向自身、不重复目标。

Automatic matches use bilingual titles, tags, summaries, headings and body text to calculate TF-IDF cosine similarity; shared tags and nearby installments in the same series receive extra weight. Category is a small secondary signal, and publication date does not determine relevance. Code blocks, controls and roadmap links are excluded from body text. Weak matches are omitted rather than used to fill every slot. Add a bilingual HTML article as usual and rebuild to update recommendations.

自动匹配使用中英文标题、标签、摘要、章节标题与正文计算 TF-IDF 余弦相似度，共同标签和同专题相邻期数额外加权。分类只作为较弱的辅助信号，发布日期不决定相关性。正文分析排除代码块、控件和专题预览链接。相关性不足时不强行补满；照常新增双语 HTML 并构建即可更新推荐。

## Evidence and observation / 证据与观察

Apply the [writing guide](writing.md) to articles and site copy, including its standards for [technical evidence](writing.md#explain-mechanisms-without-skipping-the-hard-step--不跳过最难懂的一步) and [photographs, recollections and corrected travel locations](writing.md#write-observation-before-declaring-emotion--先写观察再让情绪发生).

文章与站点文案均遵循[写作指南](writing.md)，包括[技术论述的证据](writing.md#explain-mechanisms-without-skipping-the-hard-step--不跳过最难懂的一步)，以及[照片、回忆与游记地点修正](writing.md#write-observation-before-declaring-emotion--先写观察再让情绪发生)的要求。

Start from the [article template](../../examples/article.html); follow the [language rules](language.md) and [presentation standards](presentation.md).

从[文章模板](../../examples/article.html)开始，按[双语规范](language.md)和[排版规范](presentation.md)编写。
