# Local workflow and source map / 本地工作流与源码索引

[Documentation index / 文档索引](../README.md) · [Website mission / 网站使命](../../README.md)

A static website built with native HTML, CSS, and JavaScript, without Jekyll, React, Vue, or a client-side routing framework. Each article is one HTML file containing its English and Chinese text, metadata, and any article-specific styles or scripts. Node.js scripts generate navigation, tables of contents, categories, dates, full-text search, RSS, and the sitemap at build time. The output can be hosted directly on GitHub Pages.

这是使用原生 HTML、CSS 和 JavaScript 构建的静态网站，不使用 Jekyll、React、Vue 或客户端路由框架。每篇文章使用一个 HTML 文件，包含英文、中文、元信息以及文章自己的样式和脚本。Node.js 脚本仅在构建时生成导航、目录、分类、日期、全文搜索、RSS 与站点地图，产物可直接托管到 GitHub Pages。

## Run locally / 本地运行

```bash
npm ci
npm run dev
```

Requires Node.js 24. The default preview address is `http://localhost:4173`. Changes to HTML, CSS, JavaScript, or article files trigger a rebuild; refresh the browser to see the update.

需要 Node.js 24。默认预览地址为 `http://localhost:4173`。修改 HTML、CSS、JavaScript 或文章后会自动重新构建，刷新浏览器即可查看更新。

`npm run dev` rebuilds on source changes; `npm run preview` only serves the current `dist/`. When using preview, rebuild before checking an edit. Set `PORT` to reuse the task's existing preview address. Shared behavior belongs in shared templates, styles or scripts, while article-specific content remains in its HTML.

`npm run dev` 监听源码并重新构建，`npm run preview` 只提供当前 `dist/`。使用 preview 时，查看修改前需先构建；可通过 `PORT` 沿用任务中的预览地址。共用行为放在共用模板、样式或脚本里，文章专属内容保留在对应 HTML 中。

```bash
npm run build
npm run preview
npm test
npm run test:browsers
```

See [testing and validation](testing.md) for browser installation, test coverage, and report locations.

浏览器安装、测试范围与报告位置见[测试与验证](testing.md)。

## Where the implementation lives / 实现位置

- `content/editorial.json`, `scripts/editorial-views.mjs`, `src/styles/editorial.css`

  Mission and about copy, series reading guides, curated article connections and shared layout refinements. Recommendation selection and its configuration are documented in [publishing](../authoring/publishing.md).

  使命与关于页文案、专题阅读指引、人工文章联系，以及共用布局的样式调整。推荐取文与配置归[发布指南](../authoring/publishing.md)维护。

- `scripts/profile.mjs`, `src/styles/profile.css`

  Author profile, homepage shortcuts and public links. See [publishing](../authoring/publishing.md) for the selection rules.

  作者介绍、首页快捷链接与公开主页入口。取文规则见[发布指南](../authoring/publishing.md)。

  <details>
  <summary>Archived triptych, superseded by the generated covers / 旧版三联画，现已改用程序绘制的题图</summary>

  [works.webp](../../content/assets/profile/works.webp) · Built-in imagegen / 内置 imagegen

  > Create an extremely wide horizontal editorial triptych, intended as three adjacent cover illustrations on the portfolio of a robotics researcher. Wide landscape composition, three equal-width columns, separated ONLY by dark negative space, no borders. Each drawing must be compact, CENTERED inside its own third, fully visible in the middle 56% of the image height. The three pieces share a deep nearly black forest green background #101310. A delicate precise scientific engraving in the spirit of an old East Asian woodcut printed in finely etched gold, muted jade and celadon, softly fading at the edges like an astronomical atlas on dark paper. Close attention to composition, artistic detail, crisp high contrast.
  > LEFT THIRD: a small traditional Chinese pavilion with upturned eaves on a rock crag, seen from a slight angle, dissolving on one side into hundreds of tiny glowing teal 3D point-cloud dots and a few fine wireframe scan lines. MIDDLE THIRD: an exquisite warm amber anatomical human eyeball in three-quarter view with a sharply detailed iris and sclera, the optic nerve trails away to the right, floating by itself. RIGHT THIRD: isometric closeup of an elegant square microprocessor, gold central die, parallel perfectly spaced pins with fine jade and gold traces in parallel paths fanning out from each edge exactly like an etched circuit. Each illustration the same visual scale. No labels, no letters, no numbers, no typographic elements. Keep all objects distinct, never overlapping. No paper background, no separators.

  </details>

- `scripts/illustrations.mjs`, `scripts/signature.mjs`, `src/styles/journal.css`

  [Illustrated reading links](illustrations.md), the author line and the gallery/list layouts. The browser remembers a layout choice in `feng-library-view` when local storage is available. Both layouts use the same cards. The URL retains the search term (`q`), category (`category`) and non-default sort (`sort=oldest` or `sort=title`) across reloads and navigation.

  [题图与阅读入口](illustrations.md)、文末署名及图文和列表布局。浏览器允许本地存储时，`feng-library-view` 记录读者选择的排版。两种排版共用卡片。网址保留搜索词（`q`）、分类（`category`）和非默认排序（`sort=oldest` 或 `sort=title`），便于刷新或返回后继续阅读。

- `scripts/templates.mjs`

  Shared HTML page templates.

  共享 HTML 页面模板。

- `scripts/content.mjs`

  HTML discovery, metadata validation, tables of contents, and style scoping.

  HTML 扫描、元信息校验、目录生成与样式隔离。

- `content/publications.json`, `content/publication-notes/`, `content/publication-comparisons.json`, `scripts/publications.mjs`, `scripts/publication-figures.mjs`

  The research atlas at `/publications/` uses the publisher’s title, author order, venue and DOI. File papers by issue or conference year, noting earlier online publication separately. Each ID joins the bilingual reading notes to three focus regions in an original SVG. For quantitative comparisons, keep the setup, units and source table with the data. An author manuscript can support the text without becoming a separate publication.

  研究论文页按出版社登记的题名、署名顺序、刊物或会议及 DOI 收录。按卷期年或会议年归档，另注更早的在线发表年份。每篇论文的 ID 关联双语解读和原创示意图中的三个焦点。实验对比保留条件、单位和图表出处。作者公开稿可用于核对论文内容，同一成果只列一次。

  <details>
  <summary>Research map illustration / 研究地图插图</summary>

  [lidar-town.webp](../../content/assets/publications/lidar-town.webp) · Built-in imagegen / 内置 imagegen

  > A landscape 3:2 editorial plate for a bilingual robotics research website. A small four-wheeled lidar rover maps a Chinese riverside town at night. It crosses an arched stone bridge, leaving a single glowing amber trajectory. Traditional tiled roofs and trees dissolve into precise jade lidar scan lines and point clouds. Oblique bird’s-eye view, exquisite copperplate engraving and fine Chinese landscape brushwork on near-black green paper. Keep the whole scene in one isolated oval vignette, fading to solid #101310 on all four sides. No lettering, labels, borders or logos.

  </details>

- `scripts/build.mjs`, `scripts/feeds.mjs`

  Static pages, the search index, the sitemap and three RSS feeds. `/feed.xml` remains bilingual. `/feed-en.xml` and `/feed-zh.xml` use localized titles and summaries. All three retain the same canonical article links and GUIDs.

  静态页面、搜索索引、站点地图与三份 RSS。`/feed.xml` 保持双语，`/feed-zh.xml` 和 `/feed-en.xml` 分别提供中文和英文标题及摘要。三者共用文章正式网址与条目标识。

- `src/styles/typography.css`, `content/assets/fonts/`, `scripts/prepare-fonts.py`

  Shared bilingual font roles and self-hosted WOFF2 assets. The font directory includes its own licenses, source hashes and generated `fonts.css`; these assets are copied by the normal build. `prepare-fonts.py` is a maintenance tool, not a build prerequisite. Its recorded Python dependencies and upstream downloads are needed only when regenerating the checked-in assets. Follow the [typography guide](../authoring/presentation.md#typography-and-links--字号与链接) when changing font roles, and preserve the font licenses in the deployed output. Font changes require a rebuilt preview and screenshots after `document.fonts.ready`.

  共用的双语字体分工与自托管 WOFF2 资源。字体目录包含独立许可证、源文件哈希及生成的 `fonts.css`，正常构建会直接复制这些资源。`prepare-fonts.py` 是维护工具，不是构建前置条件；只有重新生成已入库资源时，才需要其记录的 Python 依赖与上游下载。改变字体分工时遵循[字体规范](../authoring/presentation.md#typography-and-links--字号与链接)，并保留部署产物中的字体许可证。字体修改后重新构建预览，等待 `document.fonts.ready` 再截图。

- `src/scripts/surface.js`, `src/scripts/daily-math*.js`, `src/styles/daily-math.css`

  Animated homepage background and interactive dated entries. Date selection, playback, caching and archive behavior are maintained in [Daily mathematics](../authoring/daily-mathematics.md).

  首页动画背景与日期页交互。日期选择、播放、缓存与归档行为统一在[每日数学](../authoring/daily-mathematics.md)维护。

- `src/scripts/site.js`, `src/styles/site.css`

  The sticky navigation retracts while scrolling down and returns while scrolling up or using the keyboard. Expanded menus and search keep it visible. On phones, tap outside the menu or press Escape to close it. Transforms preserve the document layout, and reduced-motion preferences disable the transition.

  顶部导航向下滚动时收起，向上滚动或使用键盘时恢复；菜单或搜索打开时保持可见。在手机上点击菜单外部或按 Esc 即可收起菜单。通过平移保留原有文档布局，系统开启“减少动态效果”时取消过渡动画。

- `src/scripts/benchmark-worker.js`

  Measurements on the reader’s device, retaining all raw samples.

  在读者设备上实际测量，保留全部原始样本。

- `content/assets/memory/brain-viewer.js`, `content/assets/memory/brain-renderer.js`

  The memory article lazily loads a local anatomical mesh when its 3D figure approaches the viewport. It renders on interaction, preserves native vertical scrolling, and retains a static anatomical image if JavaScript, WebGL or the mesh is unavailable. Data provenance, shared coordinate transforms, licenses and maintenance commands belong to the [anatomy asset README](../../content/assets/memory/README.md); browser coverage is in [testing](testing.md).

  记忆文章的三维图靠近视口时才加载本地解剖网格，按交互重绘，保留原生纵向滚动；JavaScript、WebGL 或网格不可用时保留静态解剖图。数据来源、共同坐标变换、许可与维护命令见[解剖资源说明](../../content/assets/memory/README.md)，浏览器覆盖见[测试指南](testing.md)。

- [scripts/discussions.mjs](../../scripts/discussions.mjs), [src/scripts/discussions.js](../../src/scripts/discussions.js)

  Article discussion templates and the floating giscus integration.

  文章讨论区模板与浮动 giscus 接入。

- [examples/article.html](../../examples/article.html)

  Copyable examples of the shared article markup and controls.

  可复制的文章结构与共用控件示例。

- `dist/`

  Generated output. Edit sources and rebuild; direct edits here are overwritten.

  自动生成的产物。修改源文件后重新构建；直接修改此目录的内容会被覆盖。

## Keep resources proportional to the page / 按页面需要加载资源

`scripts/content.mjs` detects capabilities such as `hasCode`, `hasCompiler` and `hasReadingDemos`; `lab` comes from article metadata. `scripts/templates.mjs` uses them to include syntax highlighting, copying, compilation and demonstration scripts only on relevant articles. When adding a new markup form or renderer, update capability detection and check both a page that needs it and a page that should not load it. Do not restore unconditional site-wide script loading to fix a missing feature in one article.

`scripts/content.mjs` 识别 `hasCode`、`hasCompiler`、`hasReadingDemos` 等功能标记，`lab` 来自文章元信息；`scripts/templates.mjs` 据此只为相关页面引入高亮、复制、编译和演示脚本。新增标记写法或绘图类型时，同步核对识别逻辑，并检查需要该功能和不应加载该功能的两种页面。不为修复一篇文章漏加载，就恢复全站无条件加载。

Keep feature-specific loading policies in [daily mathematics](../authoring/daily-mathematics.md), [discussions](../operations/discussions.md) and [sharing](../operations/sharing.md). Preserve their boundaries when optimizing; measure the affected requests and visible behavior together rather than making all readers download optional resources on arrival.

[每日数学](../authoring/daily-mathematics.md)、[讨论](../operations/discussions.md)与[分享](../operations/sharing.md)分别维护其专属加载规则。优化时保留这些边界，同时检查相关请求与实际可见行为，不让所有读者打开页面就下载可选资源。
