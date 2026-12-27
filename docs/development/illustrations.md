# Illustrated reading links / 题图与阅读入口

The six [WebP sheets](../../content/illustrations/) are local build inputs. Each has three rows of three illustrations. [The build module](../../scripts/illustrations.mjs) lists the slugs in row order and cuts along the empty gutters. Only individual images in `/assets/plates/` reach readers. To add a sheet, use a new name, check its actual pixel coordinates and register the slugs. Moving an existing drawing also changes the articles and share previews that use it.

[六张 WebP 图版](../../content/illustrations/)只在构建时读取，每张三行三列。[构建模块](../../scripts/illustrations.mjs)按从左到右、从上到下的顺序登记文章标识，沿留白裁切。网站只发布切出的单幅图。新增图版时，请使用新文件名并实测留白位置。调整旧图的排列会影响对应的文章和分享图。

The eye and the processor reuse the [selected work illustration](local-workflow.md). Travel essays and chip design retain their own covers. On a new essay without dedicated artwork the card uses the legacy SVG. See [publishing](../authoring/publishing.md) for linking an illustration to a specific example and [presentation](../authoring/presentation.md) for figures that convey data.

眼球和处理器取自[代表作插图](local-workflow.md)，游记和芯片设计沿用各自的封面。没有专用配图的新文章仍可用原有 SVG 展示卡片。[发布规范](../authoring/publishing.md)介绍如何链接到例子，承担论证的图应遵守[设计与排版规范](../authoring/presentation.md)。

## Responsive delivery / 按显示尺寸加载

[The image builder](../../scripts/responsive-images.mjs) creates WebP variants in `dist/assets/resized/` before rendering HTML. The timeline and other small slots can use 160px thumbnails. Search uses the smallest available image directly. Keep the original `src` for fallback and the full artwork for sharing. When adding a new cover source or photo directory, register its size options in the builder. Keep explicit `sizes` on travel photos and the research map. Lazy cards use `auto` with a fallback width for older browsers. Keep high priority for the main visible illustration. Check actual requests with a cold cache on desktop and a high-density phone, verify image widths against their captions and test scrolling, filters and keyboard focus.

[图片构建脚本](../../scripts/responsive-images.mjs)在生成 HTML 前将多档 WebP 输出到 `dist/assets/resized/`。时间线等小图位可选用 160 像素缩略图，站内搜索直接用最小一档。保留原图 `src` 作为回退，分享图仍用完整素材。新增封面来源或照片目录时，在构建脚本中登记所需尺寸。游记照片和研究地图保留明确的 `sizes`，懒加载卡片用 `auto` 并为旧浏览器提供备选宽度。高优先级留给首屏主图。用空缓存分别检查桌面和高像素密度手机实际请求的资源，对照图注核对图片宽度，并测试滚动、筛选和键盘焦点。

## Source prompts / 图版生成记录

Built-in imagegen. Each prompt combines the opening below with one ordered list. The build needs neither a network connection to an image service nor a model key.

由内置 imagegen 生成。每次使用下方公共段落和一组有序描述。日常构建不调用绘图服务，无需配置模型密钥。

> An impeccably aligned decorative atlas of nine original scientific engravings for a robotics researcher's collected essays. A WIDE LANDSCAPE image, aspect ratio 3:2, laid out as a flawless THREE COLUMN by THREE ROW contact sheet. Exactly nine separate miniature vintage masterwork engravings on one continuous solid near-black evergreen ground #0A100C. No dividers, borders, panels, frames, lettering, text, numbers, typography, arrows, watermarks or logos. Layout precision is essential. Divide the entire canvas into 9 equal rectangles. Center one illustration in each exactly at x 16.7%, 50%, 83.3% and y 16.7%, 50%, 83.3%. The 9 illustrations must NEVER touch one another. Leave a dark margin at the four edges of each cell. Keep every entire object inside the middle 82% width and 78% height of its own cell. Similar visual weight. All illustrations isolated on the plain almost black background. A beautifully crisp high-contrast East Asian copperplate etching in luminous pale antique gold, warm amber, dark jade, malachite and delicate mint on dark paper. Abundant fine illuminated ink linework, delicate crosshatch shading, elegant dimensional depth, individually recognizable and meticulously correct silhouettes. Use rich glows sparingly. Not flat icons. No unrelated decorative elements. No background scenery. Ordered subjects in the grid:

### [Systems / 系统](../../content/illustrations/systems.webp)

> Top left: A floating isometric cutaway of three stacked rectangular computing layers, with a glowing jade lattice on the uppermost plane and threads running to contacts beneath.
>
> Top center: An orderly 5 by 4 jade matrix of luminous square memory blocks, fine arcing copper wires from each row gathering into one horizontal gold register below.
>
> Top right: One bright copper cable from the left routes through an intricate rotary brass railroad switch splitting to three different circuit chips.
>
> Middle left: A symmetric branching computation graph made of glass spheres and gold filaments, with teal sparks running back through the branches.
>
> Middle center: Three horizontal layered streams of delicate emerald and amber luminous rectangular pulses in perspective, synchronized by a delicate vertical clock with a needle.
>
> Middle right: Loose strands of golden wire pass through a precise array of tiny metal rollers, emerging as one tight parallel ribbon of teal circuits.
>
> Bottom left: An ivory punched pattern card suspended over its matching etched golden integrated circuit, thin vertical projection lines.
>
> Bottom center: A dense precision grid of copper GPU cores with a smaller single jade processor beside it, connected by a loop of elaborate shimmering wires.
>
> Bottom right: Two distinct beautifully machined interlocking gears, one jade and one copper, engraved on a shaft.

### [Mathematics / 数学](../../content/illustrations/math.webp)

> Top left: A single little gold sphere descending in a deep narrow teal valley of hand-engraved contour lines, a dotted warm-gold zigzag trajectory.
>
> Top center: Two adjacent aligned mechanical variable-step brass calipers of different openings measuring two perpendicular jade axes on a finely crosshatched plane.
>
> Top right: An exquisite watchmaker’s compass as a lion’s engraved profile emerges in swirling jade rays behind, a single bright gold needle points northeast.
>
> Middle left: An elegant mathematical wire-mesh saddle surface, uplifted edges with green and gold orthogonal cross sections.
>
> Middle center: Two overlapping tilted wire grids, a warped golden ellipse resolving into a perfect jade circle with two orthogonal axes.
>
> Middle right: A delicate chronograph stopwatch with three separate gold and teal training curves tapering toward it from the left.
>
> Bottom left: Two nearly touching upright grids of luminous square cells, one golden horizontal row and one golden vertical column lit against green.
>
> Bottom center: An exploded cube subdivided into smaller golden wireframe blocks, sparse glowing teal sub-blocks hover in perfect alignment.
>
> Bottom right: A faceted cut jade polyhedron with gold vertices and one small gold point along a taut straight chord linking two vertices.

### [Physics / 物理](../../content/illustrations/physics.webp)

> Top left: An elegant low red electric two-door sports car in side profile, fine gold mechanical contours and a few short air streaks.
>
> Top center: Cutaway of a copper electric traction motor, exploded cylindrical rotor and beautiful intricate stator windings, connected to a small bank of battery cells.
>
> Top right: Detailed rear sports tire, gold rim and fine black tread pressing on a flat illuminated emerald contact patch, three-quarter view.
>
> Middle left: A compact gold high-pressure gas cylinder linked to a flared silver thruster nozzle venting a delicate jade plume.
>
> Middle center: Top-down wireframe car chassis with four illuminated contact wheels, arcs of copper light circling the wheels, subtle crimson details.
>
> Middle right: An intricate exposed automotive radiator with fan and coiled cooling circuit around it that glows amber at one end and pale jade at the other.
>
> Bottom left: A cross section of an Antarctic ice shelf with delicate vertical strings of luminous sensor beads in deep blue ice and a single diagonal gold particle track.
>
> Bottom center: Undulating smooth gold and teal sinusoidal ribbons twisting around one another like the surface of the sea.
>
> Bottom right: Two small AI desktop supercomputers side by side in three-quarter view, a gold square machine with finely perforated mesh front panel next to a rounded silver mini workstation.

### [Statements / 财报](../../content/illustrations/accounts.webp)

> Top left: Three slightly overlapping ivory ledger pages with columns of engraved ruled lines, flowing gold strands weaving across them.
>
> Top center: A working brass mill wheel with a thin cascade of precious gold coins spilling out below it.
>
> Top right: A beautiful small leafy tree blooming out of a short stack of copper coins, visible roots entwining the stack.
>
> Middle left: A horizontal brass balance with small coins on one pan and a tiny old factory on the other, level and suspended.
>
> Middle center: A finely detailed hourglass draining golden grains into a clear jade pool in its bottom bulb.
>
> Middle right: A jeweler’s loupe examining one dark faceted emerald on a delicate valuation slip.
>
> Bottom left: A weathered thick open annual report book with a fine fountain pen and amber bookmark resting on its laid pages, horizontal composition.
>
> Bottom center: A large elegantly engraved insurance umbrella sheltering a coastal city in sea-green rainfall.
>
> Bottom right: A gilded fountain pen signing a rolled insurance contract, beside one fresh green sprout growing from a gold coin.

### [Markets / 市场](../../content/illustrations/markets.webp)

> Top left: A central grand banking hall with long gold threads fanning out over two distinct groups of miniature buildings.
>
> Top center: Two antique brass pocket watches of different sizes with entwined chains and jade clock hands.
>
> Top right: An elegant protective golden shield before a small car and a tiny house, under a swirl of jade storm clouds.
>
> Middle left: A skyline of exactly five different ornate financial towers on a shared stepped plinth, cool green windows glowing, panoramic view.
>
> Middle center: An intricate row of copper and green candlesticks interwoven with undulating horizontal liquidity lines, no axis markings.
>
> Middle right: A graceful series of small financial price candlesticks turns into a sequence of gold machine learning tokens and then a branching probability fan.
>
> Bottom left: Gold wheat ears and a grain silo, a fine gold arc connecting them to a distant warehouse.
>
> Bottom center: A small matrix of jade server racks linked by copper cables to a few stacks of coins on a workbench.
>
> Bottom right: A precise magnifying glass and a brass stopwatch hovering above a series of gold and green bars like a measured chart.

### [Library / 专题与科学](../../content/illustrations/library.webp)

> Top left: A finely anatomically detailed human brain in left profile, delicate gold neural pathways and luminous jade hippocampal detail.
>
> Top center: One exquisite long branching neuron with fine teal dendrites and a fine axon extending to the right as a train of sharp electrical pulses.
>
> Top right: A perfectly square symmetric tiled matrix in perspective with one triangular half gold, one reflected jade, clear diagonal axis.
>
> Middle left: A rectangular tile grid with three illuminated narrow diagonal bands of glowing teal and gold blocks, the rest of the matrix very dim.
>
> Middle center: An exquisite mountain landscape made of tightly spaced jade elevation contour lines, traversed by a dotted gold descent route ending at a luminous orb in the valley.
>
> Middle right: A Chinese brass abacus with rounded jade beads across the pages of an open financial ledger, warmly lit.
>
> Bottom left: A ruby red futuristic roadster sports car seen from the front three-quarter angle in the precise style of a technical cutaway engraving, bright golden airflow curves over its hood.
>
> Bottom center: A graceful tall flickering amber flame made of fine glowing golden circuit traces emerging from an exploded stack of green tensor lattices.
>
> Bottom right: An exquisite antique gold mathematical armillary sphere on a small ornate stand with delicate jade orbital trajectories and a few bright points of starlight.
