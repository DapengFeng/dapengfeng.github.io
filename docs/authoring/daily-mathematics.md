# Daily mathematics / 每日数学

[Documentation index / 文档索引](../README.md)

The homepage publishes one reviewed mathematical topic for each scheduled date in Asia/Shanghai. Dates are absolute; there is no annual reset, modulo selection, or cycling of old topics. A dated archive preserves earlier entries. Use `npm run math:check` for the current inventory and final scheduled date rather than a count copied into documentation.

首页按照北京时间的排期，每天展示一个经过核对的数学主题。排期使用完整日期，不按年度重置、不取模、不轮播旧内容，往期保留在日期归档中。当前库存与排期末日以 `npm run math:check` 输出为准，不在文档中维护一份易过时的数字。

## Files / 文件

| File / 文件 | Role / 用途 |
| --- | --- |
| `content/daily-math/topics.json` | Bilingual topic library, sources, review status and renderer IDs.<br>双语题库、来源、核对状态和绘图标识。 |
| `content/daily-math/publications.json` | Permanent date–topic–concept assignments, including the upcoming queue.<br>永久的日期、主题、知识点对应关系，包含待发布队列。 |
| `scripts/daily-math.mjs` | Validation, history protection, inventory and scheduling.<br>校验、历史保护、库存计算和排期。 |
| `scripts/daily-math-issue.mjs` | Reconciles the inventory reminder issue using the same stock calculation and threshold.<br>复用库存计算和阈值，维护余量提醒 issue。 |
| `src/scripts/daily-math-models.js` | Renderer registry and numerical models.<br>绘图注册表与数值模型。 |
| `src/scripts/daily-math-drawings.js`, `src/scripts/surface.js` | Shared drawing functions, date loading and animation controls.<br>静态图与动画共用的绘图函数、日期加载与播放控制。 |
| `scripts/daily-math-views.mjs` | Static SVG previews, dated pages and the archive.<br>静态 SVG 题图、日期页与往期目录。 |
| `src/scripts/daily-math-discrete.js` | Counting, graph theory and integer arithmetic drawings.<br>计数、图论与整数运算图示。 |
| `src/scripts/daily-math-geometry.js`, `src/scripts/daily-math-dynamics.js` | Geometry, probability and dynamics constructions with independently testable numerical functions.<br>几何、概率与动力学图示，以及可独立测试的数值函数。 |
| `src/scripts/daily-math-euclidean.js`, `src/scripts/daily-math-analysis.js`, `src/scripts/daily-math-probability.js` | Euclidean and conic constructions, calculus and numerical methods, and probability models; each module has independent numerical tests.<br>欧氏几何与圆锥曲线、微积分与数值方法、概率模型；各模块均有独立的数值测试。 |
| `src/scripts/daily-math-classical-geometry.js`, `src/scripts/daily-math-statistics.js`, `src/scripts/daily-math-combinatorics.js`, `src/scripts/daily-math-applied.js` | Classical constructions and loci, statistical reasoning, discrete structures, and applied mathematics including linear maps and signals.<br>古典几何作图与轨迹、统计推断、离散结构，以及线性映射和信号等应用数学。 |

## Add and schedule a topic / 新增与排期

1. Add a new object to `topics.json` with a permanent, unique `id` and `concept`. The concept identifies the actual mathematical question, not a color palette or a parameter choice. Start with `status: "draft"` while preparing it.

   在 `topics.json` 新增对象，填写永久且唯一的 `id` 和 `concept`。知识点标识对应实际数学问题，不以换配色或改参数作为新知识点。准备期间使用 `status: "draft"`。

2. Supply `en`, `zh`, `descriptionEn`, `descriptionZh`, `readingEn`, `readingZh`, `formula`, and `source: {url, en, zh}`. The description explains the principle; the reading text maps the diagram to that principle. Use `\(...\)` for inline mathematics. `compactFormula` may provide an equivalent narrow-screen layout for a long display equation.

   填写中英标题、原理说明、读图说明、LaTeX 公式和来源。原理说明解释知识，读图说明将画面与知识对应。行内公式使用 `\(...\)`；较长的 display 公式可用 `compactFormula` 提供等价的窄屏排版。

   An optional `related: [{url, en, zh}]` links to an existing, relevant article under `/blog/`. Use a short bilingual label that states what the article covers. Prefer one useful next step; do not imply that a related article proves or explains material it does not contain. The dated entry lists these links beside the primary source.

   可选的 `related: [{url, en, zh}]` 指向 `/blog/` 下已有且相关的文章。双语短标题应说明链接内容，优先提供一个有用的下一步，不要暗示文章解释或证明了其中并未涉及的知识。日期页在原始来源旁列出这些延伸阅读。

3. Implement a meaningful renderer and register its ID. Check the source, mathematical identities, both translations, the static frame, animation controls and mobile formula layout. Set `status: "ready"` and the actual `reviewedOn` date only after review. The renderer may be reused for a different substantive question; reusing a topic's identity or concept is forbidden.

   实现能表达原理的绘图并注册标识。核对来源、数学关系、双语对应、静态图、动画控件与移动端公式排版。检查完成后才设为 `status: "ready"`，并填写实际 `reviewedOn` 日期。不同实质问题可以复用绘图代码，但不能重复使用主题或知识点标识。

4. Append ready topics to the schedule, then build and verify:

   将已核对的主题追加到排期，再构建与验证：

   ```sh
   npm run math:plan
   npm run math:check -- --require-today
   npm run build
   npm test
   npm run test:daily-math
   npm run preview
   ```

   `npm run math:plan -- --count 5` schedules only five unscheduled ready topics. Existing assignments stay unchanged. If the queue has expired, new entries start today, leaving a truthful gap rather than inventing past publications. Commit the topic library, drawings and publication ledger together.

   `npm run math:plan -- --count 5` 只追加五个未排期的就绪主题。已有记录保持不变。若队列已经用完，新内容从今天开始，保留真实的空缺日期，不补造过去的发布记录。题库、绘图和发布记录应一起提交。

## What is checked / 检查范围

Duplicate topic IDs, concept IDs, titles, descriptions, publication dates and reused published topics fail validation. Similar English descriptions raise a review warning. Changing or deleting an already published date–topic–concept assignment fails CI when compared with the previous commit or PR base. Corrections to the explanation or drawing keep the original date and URL. The initial migration has no previous ledger to compare.

重复的主题标识、知识点标识、标题、原理说明、发布日期，以及重复发布同一主题，都会被拒绝。相似的英文说明会提示人工复核。CI 对照上一次提交或 PR 基线，阻止修改、删除已发布的日期、主题和知识点对应关系。修正说明或绘图时保留原日期和链接。初次迁移尚无旧发布记录可供对照。

Automated text checks cannot prove semantic novelty or mathematical correctness. Reviewers must reject renamed duplicates and superficial variants. There is no year-count limit on the ledger; sustaining five or ten years requires continuing to prepare distinct, correct topics. The site does not automatically scrape articles or publish unreviewed AI-generated mathematics.

文本检查不能证明知识点在语义上全新，也不能替代数学正确性核对。审核时应排除改名重复和表面变体。发布记录不设年数上限；持续五年、十年仍需不断补充准确且有实质差异的内容。网站不会自动抓取文章或发布未经核对的 AI 数学内容。

## Monthly preparation / 按月准备

At the beginning of each month, run `npm run math:check` and inspect the final scheduled date. Prepare the next month's distinct topics as drafts, review the formulas, sources, translations and diagrams, and only then use `npm run math:plan` to append the reviewed batch. Aim to finish replenishment before the inventory reminder below is triggered; the automated issue is a fallback reminder, not a substitute for review. Check the queue again after scheduling and retain the original dates, IDs and concepts of published entries.

每月初运行 `npm run math:check`，查看排期的最后日期。提前为下个月准备不重复的草稿，核对公式、来源、翻译和图示后，再用 `npm run math:plan` 追加已审核批次。尽量在下述余量提醒触发前完成补充；自动 issue 用于兜底提醒，不能代替审核。排期后再次检查库存，保留已发布条目的日期、标识与知识点。

## Inventory reminder / 余量提醒

The independent **Daily mathematics inventory** Action checks the default branch every day. Below **14 consecutive future days**, it opens a reminder issue. The threshold is owned by `MIN_FUTURE_DAYS` in `scripts/daily-math.mjs` and shared with the CLI warning. Inventory starts today, excludes today from the remaining-day count, and stops at the first missing date. If today is missing, remaining stock is zero. Drafts, unscheduled ready topics and later entries beyond a gap do not count.

独立的 **Daily mathematics inventory** Action 每天检查默认分支。连续未来余量**不足 14 天**时，自动创建提醒 issue。阈值统一定义在 `scripts/daily-math.mjs` 的 `MIN_FUTURE_DAYS` 中，与命令行警告共用。库存从当天起连续计算，余量不含今天，遇到首个缺档即停止；当天缺档时余量为零。草稿、尚未排期的就绪主题，以及缺档之后的内容不计入余量。

The reminder includes the Shanghai date, today's availability, remaining days, coverage end and first missing date. It identifies its issue by a hidden `daily-math-inventory:v1` marker, not the title. Subsequent checks update the same issue without adding daily comments; an identical same-day check makes no change. At or above the threshold, the next check closes the issue. A later shortage reopens it, including when someone manually closed it without replenishing stock. Keep the marker intact. Ordinary issues and pull requests are not modified.

提醒列出北京时间日期、今日是否排期、余量、连续覆盖末日与首个缺档日。程序通过隐藏的 `daily-math-inventory:v1` 标记识别 issue，不按标题识别。后续检查更新同一条 issue，不每天追加评论；同一天数据未变时不修改。余量补足到阈值后，下次检查自动关闭；再次不足时重新打开，包括尚未补足却被手动关闭的情况。请保留此标记。普通 issue 和 PR 不会被修改。

This check runs independently of site builds, so an empty queue can still trigger a reminder when publication fails. Invalid catalogue data or a failed GitHub API call fails the task instead of guessing the inventory or creating a replacement issue. The automation does not write topics or change the schedule. See [deployment](../operations/deployment.md) for the timer, permissions and manual run, and [testing](../development/testing.md#ci-selection-and-local-reproduction--ci-选择与本地复现) for a dry run without contacting GitHub.

检查不依赖网站构建，因此即使空库存导致发布失败，仍能创建提醒。题库校验失败或 GitHub API 请求失败时，任务直接报错，不猜测库存，也不另建替代 issue。自动化不会写入主题或修改排期。定时、权限和手动触发见[部署说明](../operations/deployment.md)，不访问 GitHub 的本地预演见[测试说明](../development/testing.md#ci-selection-and-local-reproduction--ci-选择与本地复现)。

## Daily operation / 每日运行

The homepage plays the day's animation across the opening screen. “The mathematics” presents the title, equation, explanation, reading hint and sources. Both the date and “Permalink” open the interactive entry. “Archive” opens earlier entries. For each date the build creates a JSON file with the typeset note and an SVG fallback for the dated page.

首页以当天的数学动画作为首屏背景。“背后的数学”展示题目、公式、原理、读图提示和来源。点击日期或“日期链接”可进入当日交互页，点击“往期”可浏览归档。构建时，每个日期都会生成一份含已排版说明的 JSON 文件和一张供日期页回退显示的 SVG 图。

The homepage starts with the build date and loads another date only when necessary. It checks the Shanghai date at midnight and after sleep, caching up to four entries. Dated pages keep their original topic. Without JavaScript the homepage retains the build date, and each dated page still shows its diagram, explanation, equations and sources.

首页初始显示构建当日内容，按需加载其他日期，在北京时间零点与休眠恢复时核对日期，内存最多缓存四项。日期页始终保留原主题。禁用 JavaScript 后，首页仍显示构建当日内容与实际日期，日期页仍可查看图解、说明、公式和来源。

The homepage plays automatically without controls. Only dated pages offer playback controls. Their canvas starts at the same point as the static SVG. Dragging the slider or using its arrow keys pauses the animation at the selected frame. The play button resumes it. Both pages run at up to 30 fps and suspend playback while the drawing or tab is hidden. Returning to a paused drawing leaves it paused. Playback uses no browser storage and follows the same rules with reduced motion and legacy display preferences.

首页自动播放，不显示控件。只有日期页提供播放控制。日期页从静态 SVG 对应的时刻开始播放，拖动滑块或用方向键调节时停在所选画面，点播放继续。两处动画每秒最多播放 30 帧，图形离屏或标签页隐藏时暂停，返回后保留读者原先选择的播放或暂停状态。播放不依赖浏览器存储，不受系统减少动态效果偏好和旧版显示偏好的影响。

If no entry exists for today or loading fails, the homepage removes the old topic and offers the archive. It never labels yesterday's mathematics as today's. Transient failures are retried on return to the tab and hourly. No visitor identifiers or analytics are required.

当天没有内容或加载失败时，首页移除旧主题并显示往期入口，不会把昨天的内容标成今天。临时故障会在返回页面或每小时检查时重试。整个功能不需要访客标识或访问统计。

The [daily deployment workflow](../operations/deployment.md) refreshes static pages, the archive and sitemap, and checks inventory. Low stock still produces an Actions warning and job summary; no entry today fails the inventory step. The independent inventory workflow maintains the reminder described above. Prepared topic changes at midnight do not depend on either workflow finishing on time.

现有[每日部署工作流](../operations/deployment.md)刷新静态页面、归档与站点地图，并检查库存。余量不足仍产生 Actions 警告和任务摘要；当天没有内容时库存检查失败。独立的库存工作流维护上述提醒。已准备好的主题在零点切换，不依赖任何一个工作流准时完成。

GitHub schedules can be delayed, and scheduled workflows in public repositories are disabled after 60 days without repository activity. Keep the repository active as content is replenished; manually run the workflow after re-enabling it if necessary. See [GitHub's schedule documentation](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#schedule).

GitHub 定时任务可能延迟，公开仓库连续 60 天没有活动时，定时工作流会被停用。持续补充内容也会保持仓库活跃；必要时重新启用并手动运行工作流。参见 [GitHub 定时工作流文档](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#schedule)。
