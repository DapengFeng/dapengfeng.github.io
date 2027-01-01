import {categories} from '../config.mjs';

// Category defaults are review prompts, never findings about the prose.
const reviews = {
  systems: [
    ['mechanism', '检查开头是否直接定义核心机制，并说明适用边界'],
    ['evidence', '选一句关键判断对照原始资料，标出作者从哪里开始推论'],
  ],
  travel: [
    ['photos', '核对照片、图注与相邻段落中的地点和先后次序'],
    ['observation', '连读相邻两段，留意视线、脚步或心绪在哪里转了弯'],
  ],
  essays: [
    ['observation', '区分当事人说过的话与旁人对动机的猜测，留意能改变判断的细节'],
    ['privacy', '核对正文、题图和摘要，避免细节组合暴露身份'],
  ],
  math: [
    ['derivation', '重新推导最难的一步，指出用到的前提'],
    ['example', '用一个小例子核对符号含义和推导结果'],
  ],
  physics: [
    ['assumptions', '指出模型省略了什么，检查这些假设何时失效'],
    ['evidence', '核对量纲，区分模型预测与实测值'],
  ],
  benchmark: [
    ['measurement', '检查开头的性能结论是否限定了负载、环境和计时范围'],
    ['comparison', '核对各实现的任务和正确性要求，指出无法单独归因的差异'],
  ],
  biology: [
    ['evidence', '对照原始研究，区分直接观察与机制推断'],
    ['example', '沿同一个例子追踪结构如何影响信号，标出类比的局限'],
  ],
  finance: [
    ['scope', '核对关键数字的来源、期间、主体与单位'],
    ['assumptions', '分清披露数据与估算假设，检验改变哪项假设会动摇结论'],
  ],
};

function review(id, label) {
  return {id, label, features: [`review:${id}`]};
}

export function writingBrief(category) {
  const group = categories.find(c => c.id === category);
  if (!group) throw new RangeError('Unknown writing category');
  return {
    id: `writing/brief-${category}`, domain: 'writing', context: category,
    title: `${group.name}新稿`, actions: reviews[category].map(([id, label]) => review(id, label)),
  };
}

export function writingDecisions(posts) {
  return posts.map(post => {
    const brief = writingBrief(post.category);
    const {actions} = brief;
    const first = post.headings?.find(h => h.level === 2)?.titleZh;
    if (first) actions[0].label = `对照首节「${first}」，${actions[0].label}`;
    const decision = {...brief, id: `writing/${post.slug}`, title: post.title};
    if (post.category === 'travel') return decision;
    if (post.hasCode) actions.push(review('code', '文中含代码块，选一组输入对照正文，区分预期输出与实测结果'));
    if (post.hasReadingDemos) actions.push(review('demo', '文中有交互演示，检查初始画面能否直接看出所讲的关系'));
    if (post.series?.part > 1) actions.push(review('continuity', `这是专题第 ${post.series.part} 期，检查沿用的前提与本期新增的判断`));
    return decision;
  });
}
