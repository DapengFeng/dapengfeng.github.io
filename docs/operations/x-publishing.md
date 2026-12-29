# Share new publications on X / 在 X 上分享新内容

[Documentation index / 文档索引](../README.md) · [Pages deployment / 站点部署](deployment.md) · [Article sharing / 文章分享](sharing.md)

The default branch's Pages workflow prepares editable links. It never posts for you. No X API key, GitHub personal token, separate server or activation step is required.

默认分支部署成功后，GitHub Actions 会提供预填文案的分享链接。发布由你确认。无需 X API 密钥、GitHub 个人令牌、额外服务器或启用开关。

## Publish a post / 发布推文

1. Open [Build and deploy knowledge lab](https://github.com/DapengFeng/dapengfeng.github.io/actions/workflows/deploy.yml) and select the successful publication run. Go to **Summary** and find **分享新内容 · Share on X**.

   打开[发布工作流](https://github.com/DapengFeng/dapengfeng.github.io/actions/workflows/deploy.yml)，选择本次成功部署的记录，在 **Summary** 里找到 **分享新内容 · Share on X**。

2. Click the title to check the published page. Select **发布到 X · Review on X** to open a draft with the title, a short excerpt when space permits and the canonical URL.

   点击标题可查看已发布的页面。点击 **发布到 X · Review on X**，打开已填好标题、简短摘要和正式网址的 X 编辑框。标题较长时会缩短或省略摘要。

3. Confirm the signed-in account, edit the wording and select **Post** in X. Closing the editor leaves the post unpublished. Anyone who can see this workflow can use the links with their own account. The site has no access to the account or posting history.

   核对当前登录的账号，修改文案，在 X 里点击 **发布**。直接关闭编辑框不会发帖。能查看工作流的人都可用自己的账号打开链接。网站无法访问账号，也无法得知你是否发过这条推文。

## Which entries appear / 哪些内容会出现

The build compares the public search index with the version about to go live. It uploads the Markdown file as a separate optional artifact. Only after Pages succeeds does the deployment job fetch the matching draft for the job summary. Pull requests and regression-only runs skip draft preparation.

构建时将线上公开的搜索索引与待部署的索引比较。草稿作为可选附件单独上传，不进入站点包。Pages 部署成功后才下载该次构建的草稿并写入运行摘要。拉取请求和单独的回归测试跳过草稿生成。

- Each new article and paper gets a link. Drafts, archive-only articles and series indexes are excluded. A matching URL or matching content type, date and title suppresses ordinary edits and moves.

  每篇新增文章和论文各有一个链接。跳过草稿、仅归档文章和专题目录。网址相同，或类型、日期和标题均相同，视为已有内容。

- Daily mathematics is optional. Set the Actions repository variable `X_POST_DAILY_MATH` to `true` to include the newest daily entry when it is new.

  每日数学默认不推送。如需加入，在 Actions 仓库变量中将 `X_POST_DAILY_MATH` 设为 `true`，只为新增的最新一期生成链接。

- If the live index cannot be verified, Pages still deploys and the summary offers a manual fallback. Use the article's **Share** button or copy the URL. Removing and later restoring a page, changing both title and URL or a stale public index can produce a repeat suggestion. Reopening a link opens the editor again.

  如无法核对线上索引，仍会正常部署，摘要中会提示使用文章页的 **分享** 按钮或复制网址。下架后重新发布、同时修改网址和标题、线上缓存滞后都可能让旧文再次出现。重复点击链接会重新打开编辑框。

## Local checks / 本地检查

```bash
npm run build
node scripts/x-publish.mjs --preview
node scripts/x-publish.mjs --prepare
node --test tests/x-publish.test.mjs
```

`--preview` prints local examples offline. `--prepare` reads the public site index and prints the actual differences. Neither command contacts X or sends a post.

`--preview` 离线展示样例，`--prepare` 读取线上索引并列出实际变化。两个命令都不会访问 X 或发布推文。
