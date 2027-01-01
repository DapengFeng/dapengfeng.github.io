// Observations from manuscript review. Examples resolve to public sections.
// Keep these separate from the author's preferences and outcome history.
const checks = [
  {
    categories:['systems','biology','physics'],
    question:'两种机制都能解释同一结果时，再看哪个中间量或加哪组对照能分清？',
    examples:[
      ['pytorch-03-operator-dispatch#custom-op','前向输出都正确，扰动输入再核对导数才能发现反向规则写错。'],
      ['roadster-04-cold-gas-impulse#one-second-pulse','一秒后速度相同，半秒时的速度能区分匀推和短脉冲。'],
      ['human-memory-systems#consolidation-and-sleep','学习时没有闻到气味的对照组，能检验先前建立的联系是否重要。'],
    ],
  },
  {
    categories:['benchmark','finance','biology','math'],
    question:'用实际决策所需的分母、时间窗和统计对象重算，结论还成立吗？',
    examples:[
      ['smart-money-concepts#expectancy','用已成交笔数作胜率的分母，另算触及率和成交率。'],
      ['optimizers-06-comparing-training-runs#time','按全程平均损失选出的算法，在交付时刻可能落后。'],
      ['human-memory-systems#learning-from-mechanisms','五分钟后的测验和一周后的测验，给出的学习建议相反。'],
    ],
  },
  {
    categories:['finance','physics'],
    question:'从原表或模型输入出发，带上单位复算一个关键数。算不下去时，缺哪项数据？',
    examples:[
      ['financial-statements-04-management-incentives#action-versus-incentive','回购股数扣掉净发行股数，再对照期初与期末股数。'],
      ['financial-statements-07-annual-report-practice#profit-quality','用其他损益与所得税费用对齐营业利润和净利润的增量差。'],
      ['roadster-03-four-contact-patches#combined-contact-budget','沿内后轮的纵向力、横向力和峰值能力算出利用率。'],
    ],
  },
  {
    categories:['math','finance'],
    question:'只改一个假设，数值越过哪条界线时，原来的判断会反转？',
    examples:[
      ['optimizers-03-lion#batch-evidence','区分一阶方向有利和有限步长下损失下降的错误率门槛。'],
      ['optimizers-04-sophia#two-equal-slopes','只改变曲率估计，比较一步更新前后的损失。'],
      ['llm-deployment-roi#decision','由回本期限反算能接受的缓存命中率。'],
    ],
  },
  {
    categories:['systems','benchmark','math'],
    question:'合并数据时丢掉了哪组配对关系？还原逐项记录后再核对结论。',
    examples:[
      ['heuristic-learning#retention','只保留各动作的总成本，无法评价按输入选择动作的策略。'],
      ['benchmark-with-evidence#topic-4','两组耗时区间重叠，同轮配对却能看到稳定的差值。'],
      ['dgx-spark-vs-mac-studio-local-llm#speed','拆开看每个会话的生成速度，整机吞吐量达标仍可能有人等得太久。'],
    ],
  },
  {
    categories:['essays','finance'],
    question:'同一个行为可能出于哪些不同的动机？哪些信息能帮读者判断，哪些仍是猜测？',
    examples:[
      ['listening-in-conversation#what-we-know','说到一半换了话题，可以确认谈话被打断，无法据此断定对方不重视自己的意见。'],
      ['smart-money-concepts#liquidity-sweep','前高上方的买单既可能来自空头平仓，也可能来自突破买入。'],
    ],
  },
  {
    categories:['travel'],
    question:'照片留住了哪一刻？顺着作者的目光再读一遍，文字又带你看见了什么？',
    examples:[
      ['chaoshan-streets-and-sea#shantou-arcades','从檐下仰头看招牌，再看招牌之间只剩一线的天空。'],
      ['jiuzhaigou-water-and-mountains#under-the-surface','水底石头的颜色看得分明，目光在石块和树影间来回，却拿不准水有多深。'],
    ],
  },
];

export function reviewCases(category) {
  if (!category) return checks;
  const selected = checks.filter(c => c.categories.includes(category));
  if (!selected.length) throw Error('未知文章分类。');
  return selected;
}
