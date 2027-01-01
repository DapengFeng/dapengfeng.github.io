export const site = {
  name: 'FENG / 知识实验室', author: 'Dapeng Feng', authorZh: '冯大鹏', url: 'https://dapengfeng.github.io',
  scholar: 'https://scholar.google.com/citations?hl=zh-CN&user=NLzJTWMAAAAJ&view_op=list_works&sortby=pubdate',
  github: 'https://github.com/DapengFeng',
  x: 'https://x.com/dp_feng',
  descriptionEn: 'Dapeng Feng studies robot perception and mapping, exploring intelligence and computation through experiments, code and interactive diagrams.',
  description: '冯大鹏的个人知识实验室。以机器人感知和建图为起点，用实验、代码和交互图解探究智能与计算。',
};
export const categories = [
  { id: 'math', name: '数学与算法', en: 'MATHEMATICS', symbol: '∑', description: '从抽象公式，到直觉与图形', color: '#bcf46e' },
  { id: 'physics', name: '物理与模型', en: 'PHYSICS', symbol: '∿', description: '用模型，解释世界如何运转', color: '#88bfff' },
  { id: 'systems', name: '系统与性能', en: 'SYSTEMS', symbol: '⌘', description: '走近底层，让每个周期有价值', color: '#bca4ff' },
  { id: 'benchmark', name: '基准测试', en: 'EXPERIMENTS', symbol: '▥', description: '少一点猜测，多一点测量', color: '#f3ba83' },
  { id: 'biology', name: '生命与神经科学', en: 'LIFE & NEUROSCIENCE', symbol: '◎', description: '从细胞结构到神经计算', color: '#f2a7bc' },
  { id: 'finance', name: '金融与决策', en: 'FINANCE', symbol: '≋', description: '从现金流、风险到投资决策', color: '#e6c78b' },
  { id: 'travel', name: '旅行与见闻', en: 'TRAVEL', symbol: '⌁', description: '沿途的风景，与日常之外的观察', color: '#79d5c6' },
  { id: 'essays', name: '生活随笔', en: 'EVERYDAY LIFE', symbol: '“', description: '日常相处中的观察与思考', color: '#edb697' },
];
export const escape = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
