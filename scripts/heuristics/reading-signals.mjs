import {readingPageId} from '../reading-config.mjs';
import {comparableLength} from './reader.mjs';

// These are screening bounds. A view is not an independent reader or a vote.
export function rateInterval(successes, total) {
  if (!total) return [0, 1];
  const z = 1.96, z2 = z * z, p = successes / total;
  const center = successes + z2 / 2;
  const margin = z * Math.sqrt(successes * (1 - p) + z2 / 4);
  return [Math.max(0, (center - margin) / (total + z2)), Math.min(1, (center + margin) / (total + z2))];
}

export function eligible(period, metric = 'entry') {
  const [n, dates, peak] = metric === 'depth'
    ? [period.active30, period.dates30, period.peak30]
    : [period.views, period.dates, period.peakViews];
  return n >= 20 && dates >= 3 && peak <= n / 2;
}

function summarize(rows) {
  const period = {views:0, foreground:0, active:0, active30:0, active120:0,
    dates:0, peakViews:0, dates30:0, peak30:0};
  // Several peer articles may have been read on the same date.
  for (const daily of Map.groupBy(rows, row => row.day).values()) {
    let views = 0, active30 = 0;
    for (const row of daily) {
      views += row.views;
      active30 += row.active30;
      period.foreground += row.foreground;
      period.active += row.active;
      period.active120 += row.active120;
    }
    period.views += views;
    period.active30 += active30;
    if (views) period.dates++;
    if (active30) period.dates30++;
    period.peakViews = Math.max(period.peakViews, views);
    period.peak30 = Math.max(period.peak30, active30);
  }
  return period;
}

// Require an appreciable difference as well as separated Wilson intervals.
function direction(current, reference, metric) {
  if (!eligible(current, metric) || !eligible(reference, metric)) return 0;
  const [hits, base] = metric === 'depth' ? ['active120', 'active30'] : ['active30', 'views'];
  const delta = current[hits] * reference[base] - reference[hits] * current[base];
  if (Math.abs(delta) * 10 < current[base] * reference[base]) return 0;
  const [lo, hi] = rateInterval(current[hits], current[base]);
  const [a, b] = rateInterval(reference[hits], reference[base]);
  return hi < a ? -1 : lo > b ? 1 : 0;
}

function diagnose(signal, post, peers) {
  if (!eligible(signal.current)) return;
  if (eligible(signal.previous)) {
    signal.basis = signal.previous;
    signal.reference = 'previous';
  } else {
    if (peers.length < 2) return;
    signal.basis = summarize(peers.flatMap(p => p.rows));
    signal.reference = 'peers';
    signal.peerCount = peers.length;
  }
  signal.kind = 'stable';
  // A single high-traffic peer must not drive an alert. Peer comparisons
  // cannot establish that this article improved since its previous version.
  const change = metric => {
    const value = direction(signal.current, signal.basis, metric);
    if (!value || signal.reference === 'previous') return value;
    return peers.every(p => direction(signal.current, p.signal.current, metric) === value) ? value : 0;
  };
  const entry = change('entry');
  // A complete single-language reading may take under two minutes.
  const depth = signal.minutes > 2 ? change('depth') : 0;
  if (entry < 0) {
    signal.kind = signal.metric = 'entry';
    signal.priority = 3;
    const first = {
      travel:'先看首张照片是否加载顺畅，开篇的现场描写是否被打断。保留原有行文节奏',
      benchmark:'试在首段用一组实测结果说明哪种负载适合哪种方案',
      finance:'试在首段提出一个能从文中数字核实的决策问题',
    }[post.category] ?? '核对标题承诺，试把首个具体问题或结果移到首段';
    signal.advice = first + '，下一完整周期对照 30 秒达标率。';
  } else if (depth < 0) {
    signal.kind = signal.metric = 'depth';
    signal.priority = 2;
    // A larger pool of 30-second views can dilute the conditional share
    // without losing any 120-second views per visit.
    if (signal.current.active120 / signal.current.views >= signal.basis.active120 / signal.basis.views) {
      signal.kind = 'mix';
      signal.priority = 1;
      signal.advice = '按全部浏览计算，满 30 秒的比例更高，满 120 秒的比例没有更低。先核对分母变化，暂不改稿。';
      return;
    }
    const step = {
      travel:'先核对图文是否错位，转场是否被图片截断。保留原有叙事顺序',
      biology:'在一个关键结论旁补上能区分两种解释的实验对照',
      systems:'选一个具体输入，补上系统作出选择前后的状态变化',
    }[post.category] ?? '选一处关键推理，补一个可复算的中间步骤';
    signal.advice = step + '，复查活跃满 30 秒的浏览中达到 120 秒的比例。';
  } else if (signal.reference === 'previous' && (entry > 0 || depth > 0)) {
    signal.kind = 'improved';
    signal.metric = entry > 0 ? 'entry' : 'depth';
    signal.priority = 1;
    signal.advice = '先保留现有写法，核对两期之间的改动和流量变化，下一完整周期复查。';
  }
}

function before(day, count) {
  return new Date(Date.parse(day) - count * 86_400_000).toISOString().slice(0, 10);
}

// Rows are closed Beijing dates checked by the private input adapter. For
// before/after comparisons leave a gap so neither period counts the edit day.
export function readingSignals(posts, {days, end, rows}, {previousEnd = before(end, days)} = {}) {
  const first = before(previousEnd, days - 1), split = before(end, days - 1);
  if (previousEnd >= split) throw Error('阅读对照期不能重叠。');
  const byPage = Map.groupBy(rows, row => row.page);
  const records = [];
  for (const post of posts) {
    if (post.draft || post.archiveOnly || post.archived || post.date > end) continue;
    const page = byPage.get(readingPageId(post.url)) ?? [];
    const valid = page.filter(row => !post.date || row.day >= post.date);
    const recent = valid.filter(row => row.day >= split && row.day <= end);
    const signal = {
      slug:post.slug, minutes:Math.min(post.minutesZh ?? post.minutesEn ?? post.minutes ?? 0,
        post.minutesEn ?? post.minutesZh ?? post.minutes ?? 0),
      current:summarize(recent), previous:summarize(valid.filter(row => row.day >= first && row.day <= previousEnd)),
      reference:null, basis:null, peerCount:0, kind:'insufficient', priority:0, metric:null, advice:null,
    };
    records.push({post, signal, rows:recent});
  }
  for (const record of records) {
    const {post, signal} = record;
    const peers = records.filter(p => p !== record && p.post.category === post.category && eligible(p.signal.current)
      && comparableLength(post, p.post));
    diagnose(signal, post, peers);
  }
  return new Map(records.map(({signal}) => [signal.slug, signal]));
}
