# Writing with clarity and attention / 清楚而细致的写作

[Documentation index / 文档索引](../README.md) · [Website mission / 网站使命](../../README.md)

Writing serves two parts of the mission: help readers understand something difficult, and preserve something they might otherwise overlook. Describe why the author writes and how the work helps readers; specific disciplines, tools and destinations belong in articles and reading paths, so future subjects fit without redefining the author. Keep the voice personal and concrete, without inventing credentials or promising unpublished coverage.

写作服务于使命的两个方面：帮助读者理解原本难懂的事物，留下容易被忽略的细节。作者表达重点放在为什么写、如何帮助读者；具体学科、工具与目的地放在文章和阅读路径中，使未来增加内容时不必重新定义作者身份。语气保持个人化、具体，不虚构资历，也不承诺尚未发布的内容。

These standards guide new work and revision; they do not claim every existing page already meets them or require the same headings, length or voice. Accuracy and faithfulness to the supplied material are requirements. Rhythm, openings and structure should fit the subject. See [publishing](publishing.md) for metadata and reading-entry implementation, and [presentation](presentation.md) for visual organization.

以下标准用于新增内容与修改，不代表每个现有页面都已达到，也不要求相同的标题、篇幅或声音。准确和忠于材料是底线；节奏、开头与结构应随内容变化。元信息和阅读入口的实现见[文章发布](publishing.md)，视觉组织见[排版与交互规范](presentation.md)。

## Attention is all you need

Start with the kind of attention the piece needs. In a technical explanation, let readers predict an outcome and see what changes that prediction. In a [travel essay](#write-observation-before-declaring-emotion--先写观察再让情绪发生), give readers time to notice what the writer noticed. A pause or a return to an earlier image can carry meaning. The [presentation guide](presentation.md) covers how to connect text and images.

先分清读者在读什么。技术文章让读者试着预判结果，再看哪条证据改变了判断。[游记](#write-observation-before-declaring-emotion--先写观察再让情绪发生)给读者时间，顺着作者的目光看一看。多停一会儿，或隔几段再写同一件东西，都可能有用意。图文联动见[设计与排版](presentation.md)。

## Write the investigation into the essay / 把判断的来龙去脉写出来

Read n+e’s two essays together. In [Learning Beyond Gradients](https://trinkle23897.github.io/learning-beyond-gradients/#en-breakout), a paddle keeps returning the ball while the score stalls at 387. A replay explains why working harder on interception would miss the problem. In [Beating Neural Nets with Code](https://trinkle23897.github.io/beating-neural-nets/), the author revisits an earlier prediction about ImageNet. Did the earlier experiment reveal a limit of the method or of the agent available then? That change of mind gives the second essay its subject.

把 n+e 的两篇文章连起来读。[Learning Beyond Gradients](https://trinkle23897.github.io/learning-beyond-gradients/#en-breakout) 里，挡板接得住球，分数却停在 387。回放让人看出，继续提高接球精度会错过真正的问题。到了 [Beating Neural Nets with Code](https://trinkle23897.github.io/beating-neural-nets/)，作者重读自己对 ImageNet 的判断。上一次试验究竟测到了方法的极限，还是当时写代码的智能体的极限？一次有证据的改口，就成了下一篇的起点。

When responding to a technical blog post (`读后感`), state the argument directly and use first person sparingly. Link to the original result, explain which conclusions it supports and identify the assumptions that still need testing. A diagram can help clarify a distinction. Skip the literary setup and the account of reading the post.

读技术博客写**读后感**时，直接陈述判断和依据，少用第一人称。引用原文结果时就近附链接，说明证据支持哪些推论、哪些假设仍需验证。需要时用图解释难点，省去文学铺垫和阅读过程的叙述。

Use these seven questions to edit explanatory writing. Keep the author’s voice and the existing layout. Choose the questions that serve the piece and leave the checklist out of the published text.

以下七个问题用于讲解类文章的审稿。保留作者的声音与现有布局，按题材取舍，正文不必出现这份清单，也不必分成七节。

| Principle / 原则 | What to look for / 审稿时看什么 |
| --- | --- |
| Curiosity / 好奇心 | Find the detail a plausible explanation leaves unexplained. If the summary gives the answer, open with the decision it changes. Resolve the question without withholding essential facts.<br>找出一个现有解释说不通的细节。摘要已经给出结果时，正文从它改变的决定写起。前文提出的问题要有着落，别靠隐去关键条件制造悬念。 |
| Participation / 参与感 | Give readers enough information to make a prediction before naming the method. An unchanged input and two possible outcomes often suffice. A question mark or a widget alone does little.<br>先给读者足够的条件，让他能自己猜一次，再引出方法。固定一个输入，摆出两种可能的结果，往往就够了。问号和按钮本身不能代替思考。 |
| Specificity / 具体性 | Follow one object through the hard parts. Keep the same element, unit and notation when moving from a diagram to an equation or code.<br>带着同一个具体对象走过难点。图、公式、代码中的元素、单位和记号要能对上。 |
| Causality / 因果性 | Show where the intuitive solution fails and what observation would distinguish competing explanations. Introduce a tool when that gap calls for it. If two conditions changed, say what the comparison cannot isolate.<br>写清直觉在哪一步失效，怎样观察才能区分两种解释。读者知道缺了什么，再引出工具。如果同时改了两个条件，指出这次比较还无法分辨哪一个在起作用。 |
| Evidence / 证据 | Attribute reported results, label constructed examples and separate measurements from explanations and forecasts. Include a counterexample or an unsuccessful attempt when it changes the claim. Keep enough detail to check it.<br>说清谁测到了什么，标明构造算例，分清实测、解释与预测。会改变结论的反例或失败尝试值得保留，也要给读者留下核查的条件。 |
| Personal judgment / 个人性 | State which explanation or trade-off matters and why. Name evidence that could change the choice. Never invent a trial, a memory, a past belief or a conversion to give the author a voice.<br>写清作者看重哪条证据、愿意作何取舍、什么会让判断改变。不要为了显得有个性，虚构一次实验、一段回忆、一个原先的信念或一次顿悟。 |
| Continuity / 延续性 | Close the opening question. Where a genuine uncertainty remains, name the next discriminating test. A sequel can revisit the earlier claim and show what changed.<br>先回应开头。确有疑问未决时，说明下一次怎样验证才能分出高下。续篇可以带着新证据重审旧判断，不预告尚无着落的内容。 |

Read across each section break. Does the last observation make the next step useful? Then cover the conclusion. Can readers reconstruct it from the evidence on the page, and tell where your judgment begins? Check both language editions independently.

把小标题前后的两句话连起来读。上一段的发现能解释为什么需要下一步吗？再遮住结论。读者能凭文中的证据推到哪一步，能否看出作者从哪里开始作判断？中英文各读一遍。

## Decide what the reader will gain / 先想清读者能得到什么

Consult the [local writing memory](../development/heuristics.md#writing-memory--写作记忆) while planning. Check the resulting editorial choices against the actual draft in both languages.

构思时查阅[本地写作记忆](../development/heuristics.md#writing-memory--写作记忆)。定稿前回到中英文正文，核对这些写作选择是否合适。

Before drafting, write a short working note: who is reading, what they already know, what question or experience holds the piece together, and what they should understand or notice afterward. Identify the evidence, photograph or example that can carry that promise. This is a drafting aid, not a block that must appear on the page. Narrow an oversized promise instead of padding the article to match it.

动笔前用几句工作笔记说明：读者是谁、已有何种基础、什么问题或体验贯穿全文、读完能理解或注意到什么，再找出支撑这个承诺的证据、照片或例子。这是写作工具，不必作为说明框展示在页面上。承诺过大时收窄主题，不为凑成“全面介绍”填充内容。

Treat the title, listing summary and opening as different parts of that promise. The title identifies the subject and angle. The short summary states the useful relationship or distinctive observation. The opening gives readers a concrete reason to continue. Do not repeat the same sentence in all three or advertise animations and tools in place of the subject.

标题、列表摘要和开头共同兑现一个承诺，但各有职责：标题指出对象与角度，短摘要交代有用的关系或独特观察，开头用具体内容让读者愿意继续。不在三处重复同一句话，也不用动画与工具的介绍代替内容本身。

For example, a title such as “How light becomes a neural signal” promises a bounded mechanism; “Everything about human vision” promises far more. A matrix-multiplication summary can say that changing loop order changes data reuse and cache access, rather than merely announce an “in-depth performance analysis”. Follow the existing [summary metadata](publishing.md), without adding new fields for this planning step.

例如，“光如何变成神经信号”承诺解释一段具体机制，“一篇读懂人类视觉的一切”则承诺过多。矩阵乘法的摘要可以说“循环顺序改变数据复用和缓存访问”，不必写成“深入浅出地全面分析性能优化”。沿用现有[摘要元信息](publishing.md)，无需为这一步规划新增字段。

A technical card should state one concrete relationship, in roughly 20–35 English words or one short Chinese sentence; a travel card should name the places and observations. Introduce detailed terminology where the body explains its role. For example, a compiler card can say: “Compiled code can be reused while its input assumptions hold; changing those assumptions may trigger compilation again.”

技术卡片用一句话说明具体关系，英文约 20–35 词，中文尽量简短；游记卡片交代地点与观察。具体术语留到正文解释其职责时再展开。例如，编译文章的卡片可写：“输入仍满足缓存版本的条件时，编译代码才能复用；条件变化可能触发重新编译。”

## Organize the content before filling the page / 先组织内容，再填页面

Arrange sections by the dependencies of understanding or the progression of an experience, not by how much material was collected. Give prerequisites before they are used and connect each new level to the previous one. In observations, let place, time or a recurring image guide movement without inventing chronology. A section should add a step, evidence or perspective rather than repeat the introduction.

章节顺序依据理解上的依赖或体验的推进，不依据收集了多少材料。先交代必要前提，并把新的层次接回前一层；观察中可由地点、时间或反复出现的意象引路，但不虚构行程。一节应增加步骤、证据或视角，不能重复开头。

Keep a readable main path, with optional derivations, full programs or secondary comparisons nearby when useful. Do not hide a necessary premise in a collapsed panel or require an interaction or external site to obtain the main explanation. Each article should be understandable at its stated prerequisite level; a series can link to earlier foundations instead of repeating them in full.

保留清楚的主阅读线，必要时在近旁提供可选推导、完整程序或次要对比；理解结论必需的前提不能藏在折叠区，也不应要求读者操作控件或跳到外站才能获得主要解释。每篇文章在所需基础范围内应能独立读懂，专题可链接已有基础，避免整段重复。

Make navigation describe the published content it leads to. Categories group subjects, series establish a learning sequence, and related reading connects questions. Do not add a category for a single keyword or label unrelated articles as a course. Give each explanation a concrete starting question. Retain evidence, stable references and meaningful further reading so readers can check a result or return later.

导航应准确描述它指向的已发布内容。分类组织主题，专题建立学习顺序，相关阅读连接问题。不为一个关键词就新增分类，也不把无关文章包装成课程。讲解类文章从一个具体问题入手，保留依据、稳定引用与有联系的延伸阅读，方便读者核对、回看或继续探索。

Depth should follow the question. A short observation need not acquire an experiment, and a technical derivation need not acquire a travel-style ending. Choose a form that provides enough evidence and room to think, then stop when the promise is fulfilled. Article count, word count, animation count and repeated engagement prompts are not content goals.

深度由问题决定。短篇观察不必强加实验，技术推导也不必加上游记式结尾。选择能给读者充分依据与思考空间的形式，兑现承诺后即可收束。不以文章数量、字数、动画数量或反复互动提示作为内容目标。

## Build paragraphs that move the explanation / 让段落推进理解

Give each paragraph one main job: establish an observation, explain a cause, interpret evidence or make a transition. Begin from something the preceding paragraph made available, add the missing step, and leave the reader ready for the next one. A short sentence can settle a point; a longer one can carry a relationship. Split a sentence when its nested qualifications obscure who does what, but avoid reducing connected prose to a stack of slogans.

每段承担一个主要任务：交代观察、解释原因、解读证据或完成过渡。从上一段已经建立的认识出发，补上缺的一步，再为下一段留下落点。短句可收住判断，长句可展开关系；层层限定使主语和动作模糊时就拆开，但不要把连贯文章拆成口号堆叠。

Prefer named objects and precise verbs to abstract praise. Replace “greatly improves the experience” with what changes for the reader or system. Replace “as is well known” with the explanation or source the claim needs. Remove sentences that only say “this is important”, “we will explore” or “it is worth noting” when the following sentence can state the point directly. Use lists for genuinely parallel items and prose for causal or narrative development.

用明确对象与准确动词替代抽象赞美。“大幅提升体验”应改成读者或系统具体发生什么变化；“众所周知”应改成论述需要的解释或来源。如果下一句已经能直接说明问题，就删掉只起铺垫作用的“这一点非常重要”“接下来深入探讨”“值得注意的是”。并列信息适合列表，因果与叙事展开适合连续文字。

State conclusions directly, with their evidence and conditions. Do not label them as a named person's “perspective,” “framework,” or hypothetical judgment. Explain an adopted method where it is introduced, and retain accurate attribution for actual quotations and source discussions; the case conclusion should stand on its reasoning.

结论直接写判断、依据与成立条件，不用“某某视角”“某某式结论”“用某某的框架判断”等标签，也不代拟名人的判断。采用的方法在引入处说明，真实引文与来源讨论保留准确归属；案例结论应由推理本身支撑。

Make transitions explain the dependency. “We know where the image forms; the next question is how a cell changes its electrical state” connects two problems. “Next, we introduce phototransduction” only announces a section. Headings should help readers recover the argument when scanning, without turning every paragraph into a numbered subsection.

过渡要交代前后依赖。“知道像落在哪里之后，还需要解释细胞怎样改变电状态”连接了两个问题；“接下来介绍光转导”只是宣布章节。小标题应让读者扫读时找回思路，不必把每段都切成编号小节。

## Explain mechanisms without skipping the hard step / 不跳过最难懂的一步

Carry one question and a stable example through the explanation. Start with a phenomenon or observable behavior, explain its physical, biological or computational mechanism, then show what a model preserves and leaves out. Introduce a term when the reader needs it, explain its role in the example, and use it consistently. Return to the opening question using the evidence already shown.

围绕一个问题，用稳定的例子贯穿讲解。从现象或可观察行为开始，解释物理、生物或计算机制，再说明模型保留和省略了什么。读者需要某个术语时再引入，说明它在例子里的作用，并保持用词一致。最后用已经展示的证据回答开头问题。

For example, the visual-system article follows a red cup from optical imaging to cell responses, neural signals and engineering operations. If light reduces transmitter release and two cell types respond in opposite ways, naming molecules alone does not explain the reversal: show the sign of each change and the responsible connection. Align signal traces in time, and show a center–surround filter's center value, surround value and subtraction before its formula or code.

例如，视觉系统一文以红杯为线索，从光学成像进入细胞响应、神经信号与工程运算。光照减少递质释放、两类细胞却作出相反响应时，单列分子名称无法解释反号：要展示每一步变化的方向和产生差异的连接。信号曲线在时间上对齐；中心—周围滤波先展示中心值、周围值和相减过程，再给公式或代码。

Give equations a reading path: what the symbols refer to, the assumptions or units that matter, what relation the equation expresses, and a small consequence or example. Derivations should explain why the next step follows. Code should implement an already understandable operation and show meaningful input and output. Keep notation, figure labels and variable names aligned. An analogy is useful only if its limits are clear; biological responses, physical models and engineering approximations must not silently become identical claims.

为公式提供阅读路径：符号指什么、哪些假设或单位重要、公式表达什么关系，以及一个小推论或例子。推导应解释下一步为何成立，代码应落实已能理解的操作，并展示有意义的输入与输出。符号、图中标签与变量名保持对应。类比需要交代边界，不能把生物响应、物理模型和工程近似悄悄写成同一件事。

Separate what is observed, derived, checked in source code, executed, measured, inferred or still uncertain. Cite a source beside the claim it supports; use primary sources for technical mechanisms and state relevant versions or conditions. A benchmark needs its workload, environment and measurement boundary. Do not turn an illustrative animation into measured timing or a local test into a universal result. Evidence should support the sentence, not merely decorate a reference list.

分清观察、推导、源码核对、实际执行、测量、推断和尚未确定的部分。来源靠近其支撑的论述，技术机制优先使用原始资料，并交代相关版本或条件；性能结论要说明工作负载、环境与计时边界。不把示意动画当作实测时序，也不把局部测试扩大为普遍结论。证据要支撑具体句子，不只是装饰参考文献列表。

## Report benchmarks as engineering evidence / 用工程测试报告的语气写 benchmark

Use the direct, precise voice of an engineering test report. Lead with the conclusion and its scope, then present the environment, protocol, data and engineering tradeoffs. State the implementation, workload, metric and observed difference. Avoid “I would choose”, “champion”, “wins” and conversational questions; a result does not need a contest narrative.

benchmark 采用直接、准确的工程测试报告语气。先交代结论与适用范围，再展开环境、协议、数据和工程取舍。明确实现、负载、指标与观察到的差异，不用“我会选”“冠军”“赢下”等表达，也不用聊天式设问组织正文。

Give each task a clear preferred approach when the evidence supports one, with the supporting measurements, relevant costs and conditions for switching. Distinguish the fastest measured configuration from an engineering recommendation that also considers integration, startup, memory and maintenance. Place limitations that change the choice beside the conclusion; keep the remaining detail in the methodology. Readers should be able to identify a starting choice without searching through repeated qualifications. If a necessary comparison is missing, name it instead of inventing a ranking.

证据充分时，对每类任务给出明确首选，并附上支持它的测量、相关成本和改选条件。区分“本次实测最快的配置”与兼顾接入、启动、内存及维护成本的工程建议。会改变选型的限制紧邻结论，其余细节集中在方法部分，不让反复限定淹没可执行的选择；缺少必要对比时，指出缺项，不编造排名。

Apply the evidence distinctions in the preceding section to a fair comparison: identify common work and correctness requirements, and expose differences in implementations or measurement boundaries. Preserve known host contention and other consequential conditions; a busy-host result must remain identified as such in its conclusions. Provide the recorded results and reproducible procedure through the [performance experiment guide](../development/testing.md#recorded-performance-experiments--已记录的性能实验), rather than duplicating commands here.

按上一节的证据规则组织公平比较：明确共同任务与正确性要求，交代实现方式或测量边界上的差异。保留已知的主机竞争及其他影响结论的条件，在繁忙主机上测得的结果不能在总结中变成空闲环境下的普遍排名。通过[性能实验指南](../development/testing.md#recorded-performance-experiments--已记录的性能实验)提供记录结果与复现流程，不在本规范重复维护命令。

## Write observation before declaring emotion / 先写观察，再让情绪发生

When revising a travel essay, read the passage aloud with the paragraphs on either side. In the Chaoshan essay, the chopsticks slow down before the writer puts the fans away. Cutting that pause would hurry the departure. Preserve such turns in both languages. During a site-wide edit, check the author’s voice, the order of scenes and how the photographs fit. Leave the prose intact when the only reason to change it is a preference for a faster opening or a more explicit conclusion.

修改游记时，把想改的句子连同前后两段读出声。潮汕篇里，吃到后来，筷子慢了，人也想再坐一会儿。删掉这一停顿，收扇离开的那一刻就来得太急。中英文都要留住这样的节奏。全站审稿时，核对作者的语气、场景衔接和照片位置。别为了加快开场或点明结论而改写原文。

In travel and personal essays, choose the details that distinguish this place or moment: the lettering of a sign, the spacing of boats, the color of water against stone. Let a change of scene, scale or pace carry the reader. Vary longer descriptive sentences with shorter ones that let an image settle. Do not attach a metaphor to every object; a precise detail often needs no embellishment.

游记与随笔选择能区别这个地方、这个片刻的细节：招牌上的字、船只之间的距离、水色与石头的关系。用场景、观察尺度或节奏的变化带读者往前走。较长的描写之后，可以用短句让画面停住。不为每样东西都配比喻，准确的细节常常已经足够。

A photograph supports visible detail, not a claim about an unheard sound, a taste or the author's feelings. Use supplied recollections for those experiences; do not invent weather, conversations, food locations or memories to complete a narrative. If a needed fact is missing, omit it or ask for it when essential. Let emotion emerge from the selection and arrangement of details; avoid a technical report's scaffolding and stock endings about “healing”, “the poetry of distance” or what every journey supposedly teaches.

照片能够支撑可见细节，不能证明未听见的声音、味道或作者当时的心情；这些体验需以提供的回忆为依据，不为补齐叙事虚构天气、对话、美食地点或经历。缺少事实时可以省略，确实影响内容时再询问。情绪通过细节的取舍与安排自然形成，避免技术报告式结构，也不套用“治愈了心灵”“诗与远方”或“每次旅行都教会我们”的结尾。

An ending can return to an earlier object, pause at a specific scene or answer the piece's question. It need not elevate a small experience into a general life lesson. Images should support the adjacent passage; short captions can identify the scene without repeating the paragraph. See [presentation](presentation.md) for figure and layout choices.

结尾可以回到前文的一个物件，停在具体场景，或回应贯穿全文的问题，不必把一次小经历拔高成人生道理。图片支持紧邻段落，简短图注交代场景而不重复正文。图示与布局选择见[排版与交互规范](presentation.md)。

Preserve the owner's location corrections in existing work: in the Chaoshan essay, “给阿嫲的情书” belongs to Chaozhou's Paifang Street, and the food photographs were taken in Chaozhou. Its Chaozhou section describes sightseeing before food, with the food heading “碟中有余味”. Retain these facts when rearranging photographs or prose; visual similarity is not a reason to move a scene to another city.

维护旧文章时保留作者纠正过的地点：潮汕游记中，“给阿嫲的情书”位于潮州牌坊街，美食照片也拍于潮州。潮州部分先写游览、后写美食，美食小节标题为“碟中有余味”。调整图文顺序时保留这些事实，不因画面相似就把场景移到其他城市。

## Revision examples / 修改示例

These are editing examples, not new factual claims or memories to insert into articles. Check the evidence before using a specific detail.

以下用于示范修改方法，不是可以直接加入文章的新事实或回忆。采用具体细节前仍须核对材料。

| Aim / 目的 | Weak draft / 初稿问题 | Revision direction / 修改方向 |
| --- | --- | --- |
| Explain a mechanism / 解释机制 | “Caching significantly improves efficiency.”<br>“缓存显著提高效率。” | “When the next operation reuses data already in the cache, it can avoid another main-memory access.” State when reuse actually occurs.<br>“下一次运算复用仍在缓存中的数据时，可以减少一次主存访问。”继续说明复用何时发生。 |
| Replace general praise with observation / 用观察替换赞美 | “The old street is full of history and charm.”<br>“老街充满历史底蕴，别有韵味。” | “The shop signs hang out from the arcades; looking up, the characters overlap along the street.” Use only if the photograph supports it.<br>“招牌从骑楼下伸出来，抬头看，字一层叠着一层。”仅在照片支持时采用。 |
| Interpret rather than repeat a figure / 解读图示 | “The figure shows two curves.”<br>“如图所示，有两条曲线。” | Name what is held constant and where the curves diverge, then explain what that difference means.<br>说明什么条件保持不变、曲线从哪里开始分开，以及差异意味着什么。 |

## Revise in passes / 分层修改

1. **Purpose and truth:** does the draft deliver its promise, and is each factual or personal claim supported? Remove digressions, repair missing reasoning and narrow claims before polishing sentences.

   **主旨与事实**：正文是否兑现开头承诺，事实与亲身经历是否有依据？先删离题内容、补推理缺口、收窄结论，再润色句子。

2. **Sequence and connection:** can a reader follow the example without guessing a missing term, step or location? Check that each figure and section advances the same explanation or experience.

   **顺序与关联**：读者是否需要猜测术语、中间步骤或地点才能读下去？检查每张图、每一节是否推进同一段理解或体验。

3. **Language and rhythm:** remove empty praise, repeated introductions and unnecessary jargon; vary sentence length and read the paragraph aloud. Preserve a distinctive observation or judgment instead of smoothing every sentence into generic prose.

   **语言与节奏**：删空泛赞美、重复铺垫和非必要术语，调整长短句，并通读段落。保留有辨识度的观察与判断，不把每一句磨成通用文案。

4. **Bilingual reading:** maintain the same claims, examples, emphasis and limits in both languages, while writing natural sentences in each. Recheck titles, captions and interface labels as well as body text; do not translate Chinese literary expressions word for word. Follow the [language rules](language.md).

   **双语阅读**：两种语言保持相同的论述、例子、重点与边界，同时各自成句自然。除正文外，还要核对标题、图注和界面标签；中文文学表达不逐字硬译。遵循[双语规范](language.md)。

5. **The rendered page:** read text beside its figures at mobile and desktop widths. A sentence, caption or transition that works in a source file may become unclear when separated by a large image. Use [presentation standards](presentation.md) and [visual validation](../development/testing.md#visual-acceptance--视觉验收) for the final reading pass.

   **成品页面**：在手机与桌面尺寸中对照图文阅读。源码里顺畅的句子、图注或过渡，隔着大幅图片可能就不再清楚。最后按[排版与交互规范](presentation.md)与[视觉验收](../development/testing.md#visual-acceptance--视觉验收)检查真实阅读体验。
