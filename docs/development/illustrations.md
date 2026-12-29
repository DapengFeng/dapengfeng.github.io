# Illustrated reading links / 题图与阅读入口

Each cover leads to a specific example. The two views in the strides drawing point to the same slot in memory. The thermal drawing marks the first pulse over the limit. Follow the [reading link](../../content/reading-links.json) to check the inputs, units and calculation. The drawing is shared across languages, and the adjacent link text names its destination in each language.

每幅题图都引向一个具体例子。张量步幅图中的两个视图指向同一个存储位置，热模型图中圈出了首次超温的脉冲。沿着[阅读入口](../../content/reading-links.json)能找到输入、单位和计算过程。中英文共用图形，旁边的链接文字分别说明读者将看到什么。

## Editing drawings / 修改图解

[The drawing helpers](../../scripts/plates.mjs) define a 480 × 320 coordinate system, strokes and fills. In [systems](../../scripts/systems-plates.mjs), [mathematics](../../scripts/math-plates.mjs), [science](../../scripts/science-plates.mjs) or [finance](../../scripts/finance-plates.mjs), register a function returning SVG geometry under the article slug, or use `series-` followed by the series ID. [The builder](../../scripts/illustrations.mjs) renders each drawing locally with Sharp and writes a 960 × 640 lossless WebP in `/assets/plates/`. Check that the drawing still matches the example after changing its parameters. Inspect it at article width and at 160 pixels.

[绘图函数](../../scripts/plates.mjs)统一设置 480 × 320 的坐标范围、线条与填色。在[系统](../../scripts/systems-plates.mjs)、[数学](../../scripts/math-plates.mjs)、[科学](../../scripts/science-plates.mjs)或[财报与市场](../../scripts/finance-plates.mjs)模块中，用文章标识登记一个返回 SVG 图形的函数。专题使用 `series-` 加专题标识。[构建模块](../../scripts/illustrations.mjs)通过 Sharp 在本地逐幅绘制，输出 960 × 640 的无损 WebP 到 `/assets/plates/`。修改示例参数后，应核对图解，并在文章宽度与 160 像素缩略图下分别查看。

Travel essays use their own photographs. See [publishing](../authoring/publishing.md#article-covers--文章题图) for cover selection and anchor placement and [presentation](../authoring/presentation.md#reader-first-diagrams--面向阅读的示意图) for evidence in the article.

游记保留原有实拍照片。选图与锚点设置见[发布规范](../authoring/publishing.md#article-covers--文章题图)，正文中承担论证任务的图示见[设计与排版](../authoring/presentation.md#reader-first-diagrams--面向阅读的示意图)。

## Responsive delivery / 按显示尺寸加载

[The image builder](../../scripts/responsive-images.mjs) creates WebP variants in `dist/assets/resized/` before rendering HTML. The timeline and other small slots can use 160px thumbnails. Search uses the smallest available image directly. Keep the original `src` for fallback and the full artwork for sharing. When adding a new cover source or photo directory, register its size options in the builder. Keep explicit `sizes` on travel photos and the research map. Lazy cards use `auto` with a fallback width for older browsers. Keep high priority for the main visible illustration. Check actual requests with a cold cache on desktop and a high-density phone, verify image widths against their captions and test scrolling, filters and keyboard focus.

[图片构建脚本](../../scripts/responsive-images.mjs)在生成 HTML 前将多档 WebP 输出到 `dist/assets/resized/`。时间线等小图位可选用 160 像素缩略图，站内搜索直接用最小一档。保留原图 `src` 作为回退，分享图仍用完整素材。新增封面来源或照片目录时，在构建脚本中登记所需尺寸。游记照片和研究地图保留明确的 `sizes`，懒加载卡片用 `auto` 并为旧浏览器提供备选宽度。高优先级留给首屏主图。用空缓存分别检查桌面和高像素密度手机实际请求的资源，对照图注核对图片宽度，并测试滚动、筛选和键盘焦点。
