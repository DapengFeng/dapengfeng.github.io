# Private reading statistics and Web Analytics / 私有阅读统计与访问统计

[Documentation index / 文档索引](../README.md) · [Deployment / 部署](deployment.md)

## Standard traffic metrics / 标准访问统计

The blog stays on GitHub Pages. Cloudflare hosts the analytics service; no server, DNS change, or Cloudflare proxy is required. In Cloudflare **Web Analytics**, add the hostname `dapengfeng.github.io`, then open **Manage site** and copy the `token` value from the generated `data-cf-beacon` snippet.

博客继续使用 GitHub Pages，统计服务由 Cloudflare 托管，无需另建服务器、修改 DNS 或开启 Cloudflare 代理。在 Cloudflare **Web Analytics** 添加 `dapengfeng.github.io`，然后从 **Manage site** 生成的代码中复制 `data-cf-beacon` 内的 `token` 值。

In GitHub repository **Settings → Secrets and variables → Actions → Variables**, create `CLOUDFLARE_WEB_ANALYTICS_TOKEN`. Its value must be the actual 32-character hexadecimal token, without quotes or the surrounding snippet. This is a public beacon identifier, not an account API credential. The deployment workflow passes it to the build, which adds the configured loader to all shared page layouts. Re-run the deployment workflow after changing the variable; saving an Actions variable alone does not update deployed HTML.

在 GitHub 仓库 **Settings → Secrets and variables → Actions → Variables** 新建 `CLOUDFLARE_WEB_ANALYTICS_TOKEN`，值填写真实的 32 位十六进制 token，不带引号或整段脚本。这是公开的统计站点标识，不是账号 API 密钥。部署工作流会将其传入构建，并在所有共用页面模板中加入配置好的加载脚本。修改变量后需重新运行部署工作流；只保存变量不会更新已发布的 HTML。

An unset or blank variable emits no analytics loader. A malformed value fails the build with a configuration error. Remove the variable and redeploy to disable collection. Historical redirect pages have no tracker; their destination pages are measured instead.

变量未设置或为空时不输出统计加载脚本；格式错误时构建会明确报错。移除变量并重新部署即可关闭采集。历史跳转页不加载统计脚本，由跳转后的页面记录访问。

The standard loader requests Cloudflare's module only on the exact HTTPS origin configured in `scripts/config.mjs`. It works independently of the optional reading counter below. Both exclude previews, 404 pages, redirect stubs and browsers that signal Global Privacy Control or Do Not Track.

标准加载器只在 `scripts/config.mjs` 指定的正式 HTTPS 来源请求 Cloudflare 模块。它与下方的可选阅读统计独立启用。两者均排除本地预览、404 页面、跳转页，以及发出 Global Privacy Control 或 Do Not Track 信号的浏览器。

Keep reporting aggregate: do not expose individual readers or their IP locations on the site. Do not add IP lookups for recommendations or payment routing. [Language selection](../authoring/language.md) remains local to the browser; service configuration and optional loading stay independent of visitor location.

统计保持汇总形式，不在站点上展示个体读者或其 IP 归属，不为推荐或付款分流添加 IP 查询。[语言选择](../authoring/language.md)仍在浏览器本地完成，服务配置与按需加载不依赖访客位置。

After deployment, visit the production site and check the Cloudflare dashboard after a few minutes. Network failures and blocking extensions can prevent collection; mainland China connectivity must be tested on the reader's actual network. **Visits counts visits, not deduplicated people.** See the [official setup guide](https://developers.cloudflare.com/web-analytics/get-started/), [metric definitions](https://developers.cloudflare.com/web-analytics/data-metrics/high-level-metrics/), and [FAQ](https://developers.cloudflare.com/web-analytics/faq/).

部署后访问正式网站，等待几分钟再查看 Cloudflare 后台。网络故障和拦截扩展可能使统计缺失，大陆连通性需在读者实际网络测试。**Visits 表示访问次数，不是去重人数。** 配置与统计口径见上述官方文档。

Run `npm run build` and `npm run test:analytics` to verify the integration. The browser suite intercepts every request and uses a mock beacon, so it checks loading and configuration without reporting test visits or verifying a real Cloudflare account.

运行 `npm run build` 和 `npm run test:analytics` 验证接入。浏览器测试拦截全部请求并模拟统计模块，用于检查加载和配置，不上报测试访问，也不验证真实 Cloudflare 账号中的数据。

## Optional private reading statistics / 可选的私有阅读统计

The counter stays off until a production build receives `READING_WORKER_SUBDOMAIN`. GitHub Pages serves the site. The owner's [Worker](https://developers.cloudflare.com/workers/configuration/routing/workers-dev/) accepts writes only. A private [D1 database](https://developers.cloudflare.com/d1/get-started/) holds counters. No page or public API returns a report. Enabling the counter adds a short notice to the About page.

只有正式构建设置了 `READING_WORKER_SUBDOMAIN` 才启用。网站仍由 GitHub Pages 托管。站主自己账户下的 Worker 只提供写入接口，D1 私有数据库保存统计。网站和公开接口都不返回报表。启用后，关于页会说明统计方式和退出方法。

### Owner setup / 站主配置

1. From the repository root, sign in locally and confirm the intended Cloudflare account. Create a dedicated D1 once. If the names are already in use, check ownership and existing data before proceeding. Keep the local config and API credentials out of Git.

   在仓库根目录运行。先登录并确认 Cloudflare 账户，再创建专用 D1。若同名服务已存在，先核对归属和用途。只需初始化一次，本地配置和管理凭据不进 Git。

   ```sh
   npx wrangler@4.147.0 login
   npx wrangler@4.147.0 whoami
   npx wrangler@4.147.0 d1 create feng-reading
   cp -n workers/reading/wrangler.example.jsonc workers/reading/wrangler.jsonc
   ```

2. Replace `REPLACE_WITH_YOUR_D1_DATABASE_ID` in the ignored copy with the returned database ID. Keep the binding `DB`, the hourly cleanup and disabled request logging. Apply the schema, then deploy the Worker when ready. The site's Actions workflow does not deploy Workers.

   在被忽略的 `workers/reading/wrangler.jsonc` 中，将 `REPLACE_WITH_YOUR_D1_DATABASE_ID` 替换为上一步返回的数据库 ID。保留绑定名 `DB`、每小时清理任务和关闭日志的设置。先建表，确认后再发布 Worker。网站的 Actions 工作流不会发布 Worker。

   ```sh
   npx wrangler@4.147.0 d1 execute DB --config workers/reading/wrangler.jsonc --remote --file workers/reading/schema.sql
   npx wrangler@4.147.0 deploy --config workers/reading/wrangler.jsonc
   ```

3. Verify the deployed address belongs to your account. For `https://feng-reading.<label>.workers.dev`, set the GitHub Actions repository **Variable** `READING_WORKER_SUBDOMAIN` to just `<label>` without angle brackets. Never put a URL, D1 ID or API key there. Only a lowercase DNS label is accepted. Rebuild and publish Pages. Pull requests omit this variable. To stop new submissions, remove the variable and republish. Disable the Worker route to stop requests from cached pages immediately.

   确认部署结果为自己账户的 `https://feng-reading.<子域名>.workers.dev`。在 GitHub 仓库的 **Settings / Secrets and variables / Actions / Variables** 新增 `READING_WORKER_SUBDOMAIN`。只填中间那段小写子域名，不含尖括号、完整网址、D1 ID 或密钥。重新构建并发布 Pages 后生效。PR 构建不传入此变量。停用时删除变量并重新发布。如需立即停止旧页面上报，同时关闭 Worker 路由。

### Owner report / 查看私有报表

Run locally while authenticated to the configured account. Choose 7, 30 (default) or 90 calendar days including today in Beijing time. The terminal command reads only the aggregate tables and resolves titles locally. Keep its output private and out of Actions logs and artifacts.

在登录了对应 Cloudflare 账户的本机执行。可选 7、30（默认）或 90 天，按北京时间计算，包含尚未结束的今天。命令只读汇总表，用本地文章匹配标题。请勿将输出写入公开工作流日志或构建产物。

```sh
node scripts/reading-report.mjs 30
```

- **Return share.** One browser-day per visible, focused browser per Beijing date across the site. A visit on any of the previous 30 dates counts as a return. Divide returning browser-days by all observed browser-days. Same-day reloads do not count as returns. Private browsing, storage resets, devices and a short history affect the estimate. Blocked storage excludes the browser from both sides of the ratio.

  **回访占比**按全站统计。同一浏览器每天首次在前台聚焦时计一个浏览器日，前 30 天中来过即算回访。用回访浏览器日除以全部可观察的浏览器日。同日刷新不算回访。跨设备、无痕浏览、清除存储和初期历史不足会影响结果。存储被禁用时不进入分子或分母。

- **Reading time.** For article pages, each page load with at least one foreground second counts once per Beijing date. Foreground means visible and focused. Active time expires 60 seconds after focus or the last scroll, key, pointer press or wheel event. Report per-view means and the shares reaching 30 and 120 active seconds. A page left open across midnight splits into two dates. Reloading starts a new reading. Background tabs contribute no time. Silent reading can exceed the activity window. A sudden close, sleep, blockers or connectivity loss can distort the estimate. Check availability from the reader's network.

  **文章时长**只统计博客正文。一次加载在当天有至少一秒可见且聚焦的时间才计一次。切后台或失焦时暂停。每次聚焦、滚动、按键、按下指针或使用滚轮后，最多计 60 秒活跃时间。报表显示前台与活跃时长的均值，以及活跃时间达到 30 秒和 120 秒的比例。跨午夜按天拆分，刷新另计一次阅读。静读可能超过 60 秒，突然关闭、系统休眠、网络或拦截插件也会影响结果。读者所在地区的可达性需在当地网络验证。

Use [private reading feedback](../development/heuristics.md#private-reading-feedback--私有阅读反馈) to evaluate content and related links from completed daily totals. This requires no new events, database schema or Worker deployment.

用[私有阅读反馈](../development/heuristics.md#private-reading-feedback--私有阅读反馈)从已结算的文章日汇总复核内容和相关阅读。已启用统计的站点无需添加事件、改表或重新部署 Worker。

### Data boundaries / 数据边界

The page uses separate random IDs for the browser-day and the article view. The browser keeps the last date and, only until acknowledgment or replacement on a later visit, a pending day ID and return flag. Article submissions contain a date, an independent view ID, a public article code and cumulative whole seconds. The Worker accepts only small POST bodies from the configured site origin. It does not log request bodies or store IPs, input, referrers, URLs or cross-day visitor IDs. Cloudflare handles network metadata. Origin checks limit browser access but cannot authenticate anonymous traffic.

浏览器日和文章阅读使用独立随机编号。浏览器保留上次来访日期，未确认的当日编号和回访标记只保留到确认成功或下次跨日访问时替换。文章请求仅含日期、独立阅读编号、公开文章编号和累计整秒数。Worker 只接收指定来源的小型 POST 请求。应用不记录请求正文，不存 IP、输入内容、来源网址、完整页面地址或跨日访客编号。Cloudflare 处理网络元数据。来源校验能限制浏览器请求，无法证明每条记录都来自真人。

Snapshots arrive every 60 foreground seconds and on exit or loss of focus. D1 counts only increases. Yesterday's late writes close at 00:15 Beijing time. Under normal operation the hourly job removes yesterday's temporary keys at 00:20, leaving daily aggregates. A missed job delays deletion. [D1 Time Travel](https://developers.cloudflare.com/d1/reference/time-travel/) retains recoverable history for 7 days on Free or 30 days on Paid. Verify the scheduled job and [Workers Logs](https://developers.cloudflare.com/workers/observability/logs/workers-logs/) settings after deployment.

每 60 秒及失焦、离开时提交累计快照，D1 只累计增量。北京时间 00:15 起拒收昨日记录。定时任务正常运行时在 00:20 清除昨日去重记录，保留每日汇总。任务失败会延迟清理。D1 的恢复历史另有保留期，免费版 7 天、付费版 30 天。部署后核对清理任务和日志设置。

## Offline reading study / 离线阅读测试

`scripts/reading-study.mjs` reads manual test diaries from standard input and prints an aggregate report. It is excluded from the site. The following example is synthetic. Keep private input and output in the ignored `test-results/` directory.

`scripts/reading-study.mjs` 只从标准输入读取手工测试记录，在终端打印汇总结果。它不进入网站，也不会收集线上读者的行为。下面使用模拟记录。私有输入和报表仅放在已忽略的 `test-results/` 目录下。

```sh
node scripts/reading-study.mjs <<'JSON'
[[
  {"day":"2026-01-01","page":"/blog/human-memory-systems.html","events":[[0,"focus"],[10,"activity"],[90,"hide"],[150,"focus"],[155,"end"]]},
  {"day":"2026-01-04","page":"/blog/human-memory-systems.html","events":[[0,"focus"],[35,"end"]]}
]]
JSON
```

Each inner list represents one test browser. Record the start date in Beijing time and elapsed seconds since page open. Use `focus` only when the page is visible and focused, `activity` for scrolling, tapping or typing without storing any content, `hide` or `blur` on leaving and `end` at the last observation. Active time counts up to 60 seconds after focus or activity. Report medians per page. Count each browser once per observed day, marking it as returning if it appeared on any of the preceding 30 days. Incomplete history undercounts returns.

每个内层数组代表一个测试浏览器。按北京时间记下打开页面的日期，事件时间用打开后的秒数。页面在前台且获得焦点时记 `focus`，滚动、点击或按键时只记 `activity`，不记录输入内容。切走或失焦记 `hide` 或 `blur`，观察结束记 `end`。上例第一次浏览在前台停留 95 秒，按每次聚焦或操作后最多计 60 秒估算，活跃时间为 75 秒。两者都无法证明读者一直在阅读。

报表逐篇给出时长中位数。同一浏览器同一天只计一次，之前 30 天内来过就算回访。示例的两个浏览日中有一个回访日，占 50%。历史记录不足会低估回访占比，不能据此推断独立读者的留存率。
