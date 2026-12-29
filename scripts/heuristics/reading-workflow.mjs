// Owner-only workflow. The build imports policy.mjs, never this module.
import {readingPageId} from '../reading-config.mjs';
import {loadContent} from '../content.mjs';
import {digest} from './kernel.mjs';
import {readingOrder, policy, orderForReader, validateReadingOrder} from './policy.mjs';
import {readerDecisions} from './reader.mjs';
import {closedReadingDay, readReadingWindow, readingStore, validateReadingWindow} from './reading-input.mjs';
import {eligible, readingSignals} from './reading-signals.mjs';
import {supportedReadingMoves} from './reading-rank.mjs';

const dayMs = 86_400_000;
const shift = (day,n) => new Date(Date.parse(day) + n * dayMs).toISOString().slice(0,10);
const privateSession = () => !process.env.CI && !process.env.GITHUB_ACTIONS;
const stale = (data,now) => data.end < shift(closedReadingDay(now),-7);
const refresh = '请运行 npm run hs -- reading sync 更新本机汇总。';
const short = '样本不足，暂不调整。';
const rate = (hits,base) => base ? hits + '/' + base + '（' + (100 * hits / base).toFixed(1) + '%）' : '—';
const evidence = p => '满 30 秒 / 浏览 ' + rate(p.active30,p.views) + '，满 120 秒 / 满 30 秒 ' + rate(p.active120,p.active30);
const source = s => s.reference === 'peers' ? s.peerCount + ' 篇同类文章' : '本篇上期';
const indicator = s => s.metric === 'depth' ? '120 秒 / 30 秒' : '30 秒 / 浏览';
const contrast = s => {
  const measure = p => s.metric === 'depth' ? rate(p.active120,p.active30) : rate(p.active30,p.views);
  const label = indicator(s) + ' · ' + source(s) + ' ' + measure(s.basis) + '，本期 ' + measure(s.current);
  if (s.metric !== 'depth') return label;
  const overall = p => '30 秒 ' + rate(p.active30,p.views) + '、120 秒 ' + rate(p.active120,p.views);
  return label + '。按全部浏览计算，' + source(s) + ' ' + overall(s.basis) + '，本期 ' + overall(s.current);
};

function priority(signals) {
  return [...signals.values()].filter(s => s.advice).sort((a,b) => b.priority - a.priority || a.slug.localeCompare(b.slug));
}

// Authoring commands stay offline. Reading evidence never votes in the author journal.
export async function readingHints(slug, {store=readingStore(), now=new Date(), load=loadContent}={}) {
  if (!privateSession()) return [];
  let data;
  try { data = store.load(now); }
  catch { return ['本机阅读汇总不可用。' + refresh]; }
  if (!data) return [];
  if (stale(data,now)) return ['本机阅读汇总已过期。' + refresh];
  const page = slug && readingPageId('/blog/' + slug + '.html');
  if (new Set(data.rows.filter(row => !page || row.page === page).map(row => row.day)).size < 3) return [];
  let posts;
  try { posts = await load(); }
  catch { return ['稿件索引尚不可用，暂缓阅读复核。']; }
  const signals = readingSignals(posts,data);
  if (!slug) {
    const queue = priority(signals).filter(s => s.kind !== 'improved').slice(0,5);
    return queue.map(s => '阅读复核 · ' + s.slug + ' · ' + indicator(s) + '，详见 npm run hs -- reading article ' + s.slug);
  }
  const s = signals.get(slug);
  if (!s?.advice) return [];
  return ['阅读观察（本地，不能定位离开段落） · ' + contrast(s), '  ' + s.advice];
}

function reviseOrder(order, slug, move) {
  const moves = order.moves.filter(m => m.source !== slug);
  if (move) moves.push(move);
  return validateReadingOrder({version:1,moves:moves.sort((a,b) => a.source.localeCompare(b.source,'en'))});
}

export function previewReading(posts, data, order=readingOrder, active=policy) {
  const signals = readingSignals(posts,data);
  const decisions = readerDecisions(posts).decisions;
  const moves = supportedReadingMoves(decisions,signals,active,order.moves);
  const changes = [];
  const same = (a,b) => a.source === b.source && a.over === b.over && a.promote === b.promote;
  for (const move of moves) {
    // Withdraw a previous adjustment before approving another for this source.
    if (order.moves.some(m => m.source === move.source)) continue;
    const d = decisions.find(d => d.id === 'reader/' + move.source);
    const next = reviseOrder(order,move.source,move);
    const visible = rules => [...d.locked, ...orderForReader(d,active,rules).map(a => a.id)].slice(0,3);
    const before = visible(order), after = visible(next);
    if (before.join() === after.join()) continue;
    const id = digest([data,active,order,d,move,before,after]);
    changes.push({id,move,before,after,next});
  }
  const revisit = order.moves.filter(m => !moves.some(p => same(m,p)));
  return {signals,changes,revisit};
}

export function compareRevision(post, data, date) {
  if (!/^\d{4}-\d\d-\d\d$/.test(date) || !Number.isFinite(Date.parse(date)) || shift(date,0) !== date)
    throw Error('请提供实际上线日期 YYYY-MM-DD（北京时间）。');
  const first = shift(data.end,1 - 2 * data.days);
  const start = post.date > first ? post.date : first;
  const span = Math.min(Date.parse(date)-Date.parse(start), Date.parse(data.end)-Date.parse(date)) / dayMs;
  const days = Math.floor(span / 7) * 7;
  if (days < 7) throw Error('排除上线当天，前后各需至少 7 个已结算日。请等数据齐备或扩大同步范围。');
  const previousEnd = shift(date,-1), end = shift(date,days);
  const signals = readingSignals([post],{...data, days, end},{previousEnd});
  return {signal:signals.get(post.slug), days, end, previousEnd};
}

function details({signal:s,previousEnd,days,end}) {
  const stats = p => p.dates + ' 天有记录，' + p.views + ' 次浏览 · ' + evidence(p);
  const lines = [s.slug,
    '  ' + shift(previousEnd,1-days) + ' 至 ' + previousEnd + ' · ' + stats(s.previous),
    '  ' + shift(end,1-days) + ' 至 ' + end + ' · ' + stats(s.current)];
  if (s.reference === 'peers') lines.push('  参照 ' + source(s) + ' · ' + evidence(s.basis));
  lines.push('  ' + (s.advice ? contrast(s) + '。' + s.advice : s.kind === 'insufficient' ? short : '暂未发现需要调整的差异。'));
  if (s.minutes <= 2) lines.push('  短文不按 120 秒指标提出改稿建议。');
  return lines;
}

function summary({signals,changes,revisit}, {end,days}) {
  const seen = [...signals.values()].filter(s => s.current.views);
  const count = seen.filter(s => eligible(s.current)).length;
  const queue = priority(signals);
  const lines = ['本机阅读复核 · 北京时间 · 每期 ' + days + ' 天 · 截至 ' + end,
    '本期有阅读记录 ' + seen.length + ' 篇，样本可供比较 ' + count + ' 篇。按浏览计数，不能定位离开段落或判断改动的因果效果。'];
  if (!count) lines.push(short + '每篇需至少 20 次浏览，分布在至少 3 天，且单日不超过一半。');
  if (seen.length > count) {
    const pending = seen.filter(s => !eligible(s.current)).sort((a,b) => b.current.views - a.current.views);
    lines.push('待积累样本（至多列 5 篇，可用 reading article 查看详情）');
    for (const {slug,current} of pending.slice(0,5)) lines.push('  ' + slug + ' · ' + current.views + ' 次浏览，分布在 ' + current.dates + ' 天');
  }
  if (count && !queue.length) lines.push('缺少可比样本或差异不明确，维持现有内容。');
  for (const s of queue) lines.push('',s.slug + ' · ' + contrast(s), '  ' + s.advice);
  lines.push('', '接着读 · ' + changes.length + ' 项待审。依据目标文章整体阅读表现，未采集推荐曝光或点击。');
  for (const {id,move,before,after} of changes) {
    lines.push(move.source, '  当前 ' + before.join(' / '), '  预览 ' + after.join(' / '));
    for (const slug of [move.promote,move.over]) {
      const {previous,current} = signals.get(slug);
      const rates = p => '30 秒 ' + rate(p.active30,p.views) + '、120 秒 ' + rate(p.active120,p.views);
      lines.push('  ' + slug + ' · 上期 ' + rates(previous) + '，本期 ' + rates(current));
    }
    lines.push('  确认后运行 npm run hs -- reading apply ' + id);
  }
  for (const m of revisit) lines.push(m.source + ' 的原调整缺少当前支持，请复核。可运行 npm run hs -- reading reset ' + m.source);
  return lines;
}

async function fromInput(input, now) {
  if (input.isTTY) throw Error('请从标准输入提供文章日汇总 JSON。');
  let text = '';
  for await (const chunk of input.setEncoding('utf8')) {
    if (text.length + chunk.length > 4 * 1024 * 1024) throw Error('汇总过大。');
    text += chunk;
  }
  let data;
  try { data = JSON.parse(text); }
  catch { throw Error('无法解析阅读汇总 JSON。'); }
  return validateReadingWindow(data,now);
}

export async function readingCommand(args, {
  store = readingStore(), now = new Date(), load = loadContent, query, input = process.stdin,
  order = readingOrder, saveOrder,
}={}) {
  if (!privateSession()) throw Error('请在本机私有终端查看阅读反馈。');
  const [action, value, date] = args;
  const usage = '用法  npm run hs -- reading [sync [7|30|90] | import | article <slug> | compare <slug> <上线日> | apply <编号> | reset <slug> | clear]';
  const saved = ['已更新 scripts/heuristics/reading-order.json，仅含文章标识。请检查差异并重新构建。'];
  if (action === 'clear' && args.length === 1) {
    store.clear();
    return ['已清除本机阅读汇总，已审阅的推荐顺序不变。'];
  }
  if (action === 'reset' && args.length === 2) {
    if (!order.moves.some(m => m.source === value)) throw Error('该来源没有已启用的阅读调整。');
    saveOrder(reviseOrder(order,value));
    return saved;
  }
  const sync = action === 'sync' && (args.length === 1 || args.length === 2 && ['7','30','90'].includes(value));
  const ingest = action === 'import' && args.length === 1;
  if (args.length && !sync && !ingest && !(args.length === 2 && ['article','apply'].includes(action)) &&
      !(action === 'compare' && args.length === 3)) throw Error(usage);
  const data = sync ? readReadingWindow({days:Number(value ?? 30),now,query}) : ingest ? await fromInput(input,now) : store.load(now);
  if (!data) throw Error(refresh);
  if (stale(data,now)) throw Error('阅读汇总已过期。' + refresh);
  const posts = await load();
  if (sync || ingest) {
    const pages = new Map(posts.filter(p => !p.draft && !p.archiveOnly && !p.archived).map(p => [readingPageId(p.url),p.date]));
    data.rows = data.rows.filter(row => pages.has(row.page) && row.day >= pages.get(row.page));
    store.save(data,now);
  }
  if (action === 'article' || action === 'compare') {
    const post = posts.find(p => p.slug === value);
    const signal = readingSignals(posts,data).get(value);
    if (!signal) throw Error('找不到统计期内可比较的公开文章。');
    const compared = action === 'compare' ? compareRevision(post,data,date)
      : {signal,days:data.days,end:data.end,previousEnd:shift(data.end,-data.days)};
    return [...details(compared),'按浏览计数，不能识别离开段落。流量来源等变化也可能影响结果。'];
  }
  const report = previewReading(posts,data,order);
  if (action === 'apply') {
    const hit = report.changes.find(c => c.id === value);
    if (!hit) throw Error('未找到有效的推荐调整，请重新预览。');
    saveOrder(hit.next);
    return saved;
  }
  return summary(report,data);
}
