# Agent entry point / Agent 工作入口

Start with the [mission](README.md) and use the [documentation index](docs/README.md) to read only the guides relevant to the task. Each rule has one owning guide; link to it instead of copying it. A later explicit user instruction takes precedence. Distinguish current behavior from a proposal and update the owning guide when behavior changes.

先了解[网站使命](README.md)，再从[文档索引](docs/README.md)按任务阅读相关指南。每项规则只在一份归属文档维护，其他位置使用链接，不复制正文。用户后续的明确指示优先；区分现有行为与建议，行为变化时同步更新归属文档。

| Task / 任务 | Guide / 规范归属 |
| --- | --- |
| Mission, content structure, prose and evidence / 使命、内容组织、文笔与依据 | [Writing / 内容与写作](docs/authoring/writing.md) · [n+e narrative approach / 叙事方法](docs/authoring/writing.md#write-the-investigation-into-the-essay--把判断的来龙去脉写出来) |
| Page layout, diagrams, controls, equations and code / 页面、图示、控件、公式与代码 | [Presentation / 设计与排版](docs/authoring/presentation.md) |
| Article metadata, dates, series and recommendation selection / 文章元信息、日期、专题与推荐取文 | [Publishing / 发布与推荐](docs/authoring/publishing.md) |
| Language behavior and paired markup / 语言行为与双语标记 | [Language / 双语规范](docs/authoring/language.md) |
| Daily topics, homepage animation and dated interactions / 每日主题、首页动画与日期页交互 | [Daily mathematics / 每日数学](docs/authoring/daily-mathematics.md) |
| Sources, preview, loading and checks / 源码、预览、加载与检查 | [Local workflow / 本地工作流](docs/development/local-workflow.md), [testing / 测试](docs/development/testing.md) |
| Prioritize checks and reviews, evaluate feedback / 检查与审稿排序、反馈评估 | [Heuristic system / 启发式系统](docs/development/heuristics.md) |
| Deployment, search, analytics, discussions, sharing and support / 部署、搜索、统计、讨论、分享与赞赏 | [Service guides / 服务文档](docs/README.md#3-deployment-and-services--部署与服务) |

Inspect `git status` and the relevant diff before editing; preserve existing work. Edit sources, not generated `dist/`. Commit or push when requested. Keep ignored private research, local environment settings and account details out of public documentation and commits.

修改前检查 `git status` 和相关差异，保留已有工作。修改源码，不编辑生成的 `dist/`；按用户请求提交或推送。已忽略的私人研究、本地环境配置和账号资料不进入公开文档或提交。

Use `npm run hs -- plan` to prioritize checks. Follow [feedback and compression](docs/development/heuristics.md#absorb-feedback-and-compress-history--吸收反馈与压缩历史) for browser results, author judgments and recurring corrections. When working on blog content, automatically distill the author's own writing feedback in the active exchange using the [writing memory workflow](docs/development/heuristics.md#writing-memory--写作记忆). Run `npm run hs -- writing <slug|category>` before drafting or revising, apply the relevant principles, then run `npm run hs -- review <slug>` and check both editions. Never import chat transcripts.

有改动时用 `npm run hs -- plan` 安排检查。浏览器结果、作者评价和重复纠正按[反馈与压缩流程](docs/development/heuristics.md#absorb-feedback-and-compress-history--吸收反馈与压缩历史)处理。处理博客内容时，按[写作记忆流程](docs/development/heuristics.md#writing-memory--写作记忆)自动提炼当前交流中作者本人的写作反馈。动笔或修订前运行 `npm run hs -- writing <slug|category>` 并应用适用的原则，完稿后运行 `npm run hs -- review <slug>`，复核中英文。不导入聊天记录。

For a readership-driven review, follow [private reading feedback](docs/development/heuristics.md#private-reading-feedback--私有阅读反馈). Refresh the local snapshot once, test one editorial hypothesis at a time, and keep the numbers out of published copy and CI logs.

根据阅读行为优化时，按[私有阅读反馈](docs/development/heuristics.md#private-reading-feedback--私有阅读反馈)刷新一次本地快照，每次验证一个改稿假设。统计数字不进入公开文章或 CI 日志。

Verify the current preview port and build state. A local preview, a commit, a push and a Pages deployment are different outcomes. Run checks appropriate to the change and inspect screenshots for visual work. Report the actual changes, checks and unresolved limits; do not claim that mocks prove a live publication, login or payment, or perform such actions as a test side effect.

核对当前预览端口与构建状态。本地预览、提交、推送和 Pages 部署是不同结果。按影响范围执行检查，视觉修改实际查看截图。交代真实修改、检查结果与剩余限制，不把模拟检查说成真实发布、登录或付款，也不把这些操作作为测试副作用。
