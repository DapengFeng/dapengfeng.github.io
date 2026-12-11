// Small, exact experiments used by the statistics gallery.
const green = '#c5ec96', gold = '#e5bf82', blue = '#83bec8', faint = '#9ab79d58';
const sum = values => values.reduce((total, value) => total + value, 0);
const mean = values => sum(values) / values.length;
const round = value => value.toFixed(2);
const sample = [1, 2, 2, 4, 5, 8];
const scores = [[.88, 1], [.76, 0], [.67, 1], [.55, 1], [.41, 0], [.31, 1], [.22, 0], [.12, 0]];

export function empiricalCount(values, threshold) {
  return values.filter(value => value <= threshold).length;
}
export function location(values) {
  const sorted = [...values].sort((a, b) => a - b);
  const mid = (sorted.length - 1) / 2;
  return {mean: mean(values), median: (sorted[Math.floor(mid)] + sorted[Math.ceil(mid)]) / 2};
}
export function centeredSquares(values) {
  const center = mean(values);
  return sum(values.map(value => (value - center) ** 2));
}
const observations = [[-2, -1], [-1, -.8], [0, .2], [1, .4], [2, 1.2]];
export function slopeLoss(slope) {
  return sum(observations.map(([x, y]) => (y - slope * x) ** 2));
}
export function rocPoint(threshold) {
  const hit = group => scores.filter(([score, observed]) => observed === group && score >= threshold).length / 4;
  return [hit(0), hit(1)];
}
export function pooledRates(weightA, weightB) {
  return [.9 * weightA + .4 * (1 - weightA), .8 * weightB + .3 * (1 - weightB)];
}
function choose(n, k) {
  if (k < 0 || k > n) return 0;
  let result = 1;
  for (let i = 1; i <= Math.min(k, n - k); i++) result *= (n - i + 1) / i;
  return result;
}
export function hypergeometric(n, marked, draws, k) {
  return choose(marked, k) * choose(n - marked, draws - k) / choose(n, draws);
}
export function waitForThird(t, p) {
  return t < 3 ? 0 : choose(t - 1, 2) * p ** 3 * (1 - p) ** (t - 3);
}
export function couponWaits(n) {
  return Array.from({length: n}, (_, seen) => n / (n - seen));
}
export function doorOutcome(prize) {
  // Always start at door one. If both alternatives are empty, open the lower door.
  const opened = [2, 3].find(door => door !== prize);
  return {opened, switched: 5 - opened};
}
export function reliability(r) {
  return [r * r, 1 - (1 - r) ** 2];
}
export function lorenz(values) {
  const sorted = [...values].sort((a, b) => a - b), total = sum(sorted);
  const points = [[0, 0]];
  let cumulative = 0, area = 0;
  for (const [i, income] of sorted.entries()) {
    const previous = cumulative;
    cumulative += income / total;
    area += (previous + cumulative) / (2 * sorted.length);
    points.push([(i + 1) / sorted.length, cumulative]);
  }
  return {points, gini: 1 - 2 * area};
}
export function weibull(t, shape) {
  const hazard = shape * t ** (shape - 1), survival = Math.exp(-(t ** shape));
  return {hazard, survival, density: hazard * survival};
}
export function pinball(y, forecast, quantile) {
  const error = y - forecast;
  return error >= 0 ? quantile * error : (quantile - 1) * error;
}
const pinballData = [1, 2, 3, 5, 8];
const pinballRisk = q => mean(pinballData.map(y => pinball(y, q, .75)));

// All 27 ordered resamples of size three from the observed values 0, 1, 2.
export const resamples = Array.from({length: 27}, (_, i) => [Math.floor(i / 9), Math.floor(i / 3) % 3, i % 3]);
const resampleCounts = Array(7).fill(0);
for (const values of resamples) resampleCounts[sum(values)]++;
export function countLikelihood(k, n, p) {
  return choose(n, k) * p ** k * (1 - p) ** (n - k);
}

// Chart coordinates are fractions of a common plotting area. Panels can be split horizontally.
function panel(left = -4.05, right = 4.05, bottom = -1.52, top = 1.57) {
  return (u, v) => [left + (right - left) * u, bottom + (top - bottom) * v];
}
const chart = panel(), leftPanel = panel(-4.05, -.55), rightPanel = panel(.55, 4.05);
function axes({line}, at = chart) {
  line([at(0, 1), at(0, 0), at(1, 0)], faint, 1);
}
function bar({line}, at, x, height, width, color) {
  const path = [at(x - width / 2, 0), at(x - width / 2, height), at(x + width / 2, height), at(x + width / 2, 0)];
  line(path, color, 1.5, color + '36');
}
function title({label}, left, right) {
  label([-4.1, 2.3], left, blue);
  label([.55, 2.3], right, gold);
}
function footer({label}, left, right) {
  label([-4.1, -2.23], left, green);
  label([.55, -2.23], right, gold);
}
const scenes = {
  'empirical-cdf'(h) {
    const cursor = 9 * h.progress;
    axes(h);
    let previous = 0;
    for (const value of new Set(sample)) {
      const next = empiricalCount(sample, value) / sample.length;
      const before = empiricalCount(sample, previous) / sample.length;
      h.line([chart(previous / 9, before), chart(value / 9, before)], blue);
      h.line([chart(value / 9, before), chart(value / 9, next)], faint, 1);
      h.dot(chart(value / 9, next), blue, 3);
      previous = value;
    }
    h.line([chart(8 / 9, 1), chart(1, 1)], blue);
    h.line([chart(cursor / 9, 0), chart(cursor / 9, 1)], gold, 1);
    h.dot(chart(cursor / 9, empiricalCount(sample, cursor) / 6), green, 5);
    title(h, 'Fₙ(x)', 'n = 6'); footer(h, 'x = ' + round(cursor), 'N≤x = ' + empiricalCount(sample, cursor));
  },
  'median-resistance'(h) {
    const high = 4 + 12 * h.progress, values = [0, 1, 2, 3, high], stat = location(values);
    const x = v => chart(v / 16, .5)[0];
    h.line([[x(0), 0], [x(16), 0]], faint);
    values.forEach((v, i) => h.dot([x(v), 0], i === 4 ? gold : blue, 4.5));
    h.line([[x(stat.mean), .3], [x(stat.mean), 1.35]], green, 2);
    h.line([[x(stat.median), -.3], [x(stat.median), -1.35]], blue, 2);
    title(h, '0, 1, 2, 3, x', 'x = ' + round(high)); footer(h, 'x̄ = ' + round(stat.mean), 'm = 2');
  },
  'bessel-correction'(h) {
    const p = .06 + .88 * h.progress;
    const pairs = [[0, 0], [0, 1], [1, 0], [1, 1]];
    const weights = [(1 - p) ** 2, p * (1 - p), p * (1 - p), p * p];
    const expected = sum(pairs.map((values, i) => weights[i] * centeredSquares(values)));
    axes(h, leftPanel); axes(h, rightPanel);
    weights.forEach((mass, i) => {
      bar(h, leftPanel, (i + .5) / 4, mass, .16, pairs[i][0] === pairs[i][1] ? faint.slice(0, 7) : blue);
      h.label([leftPanel((i + .25) / 4, 0)[0], -1.95], pairs[i].join(''), blue);
    });
    bar(h, rightPanel, .27, 3.6 * expected / 2, .22, gold);
    bar(h, rightPanel, .71, 3.6 * expected, .22, green);
    const target = 3.6 * p * (1 - p);
    h.line([rightPanel(0, target), rightPanel(1, target)], blue, 1);
    title(h, 'p = ' + round(p), 'n = 2'); footer(h, '', '÷2      ÷1');
  },
  'least-squares-residuals'(h) {
    const slope = -.1 + 1.4 * h.progress;
    const at = (x, y) => leftPanel((x + 2.1) / 4.2, (y + 2.85) / 5.7);
    h.line([at(-2.05, -2.05 * slope), at(2.05, 2.05 * slope)], gold);
    for (const [x, y] of observations) {
      h.line([at(x, y), at(x, slope * x)], blue, 2);
      h.dot(at(x, y), blue, 3.5);
    }
    const cost = b => rightPanel((b + .1) / 1.4, slopeLoss(b) / 6.4);
    axes(h, rightPanel); h.curve(cost, -.1, 1.3, green); h.dot(cost(slope), gold, 4.5);
    title(h, 'y = bx', 'Σe²'); footer(h, 'b = ' + round(slope), 'Σe² = ' + round(slopeLoss(slope)));
  },
  'roc-threshold'(h) {
    const threshold = 1 - h.progress;
    for (const [score, truth] of scores) {
      h.dot(leftPanel(score, truth ? .7 : .3), truth ? green : blue, score >= threshold ? 5 : 2.5);
    }
    h.line([leftPanel(threshold, .08), leftPanel(threshold, .92)], gold);
    axes(h, rightPanel);
    const states = [rocPoint(1), ...scores.map(([score]) => rocPoint(score))];
    h.line(states.map(point => rightPanel(...point)), blue);
    h.dot(rightPanel(...rocPoint(threshold)), gold, 5);
    title(h, 'score ≥ c', 'ROC'); footer(h, 'c = ' + round(threshold), 'FPR, TPR');
  },
  'simpson-reversal'(h) {
    const a = .5 - .4 * h.progress, b = .5 + .4 * h.progress;
    const rates = pooledRates(a, b);
    axes(h);
    const groups = [[.9, .8], [.4, .3], rates];
    groups.forEach(([rateA, rateB], i) => {
      const x = (i + .5) / 3;
      bar(h, chart, x - .055, rateA, .08, green);
      bar(h, chart, x + .055, rateB, .08, gold);
    });
    title(h, 'A   w = ' + round(a), 'B   w = ' + round(b));
    h.label([-3.25, -2.05], 'I', blue); h.label([-.65, -2.05], 'II', blue); h.label([2.15, -2.05], 'I + II', blue);
  },
  'hypergeometric-draw'(h) {
    const cursor = h.progress * 4.9, k = Math.floor(cursor);
    const probability = hypergeometric(10, 4, 4, k);
    for (let i = 0; i < 10; i++) h.dot(leftPanel(.12 + .185 * (i % 5), i < 5 ? .65 : .33), i < 4 ? gold : blue, 5);
    axes(h, rightPanel);
    for (let i = 0; i <= 4; i++) bar(h, rightPanel, (i + .5) / 5, 1.95 * hypergeometric(10, 4, 4, i), .14, i === k ? gold : blue);
    h.dot(rightPanel(cursor / 5, 0), green, 4);
    title(h, 'N = 10, K = 4', 'n = 4'); footer(h, 'k = ' + k, 'P = ' + probability.toFixed(3));
  },
  'negative-binomial-wait'(h) {
    const p = .28 + .54 * h.progress;
    axes(h);
    for (let t = 3; t <= 15; t++) {
      bar(h, chart, (t - 2.5) / 13, 1.7 * waitForThird(t, p), .052, t === 3 ? gold : blue);
    }
    const average = (3 / p - 2.5) / 13;
    h.line([chart(average, 0), chart(average, 1)], green, 1.4);
    title(h, 'r = 3', 'p = ' + round(p)); footer(h, 't = 3 … 15', 'E[T] = ' + round(3 / p));
  },
  'coupon-collector'(h) {
    const waits = couponWaits(6), total = sum(waits), u = h.phase * total;
    let start = 0;
    waits.forEach((w, i) => {
      const active = u >= start && (u < start + w || i === 5), color = active ? gold : blue;
      const mid = (start + w / 2) / total, width = w / total;
      bar(h, chart, mid, w / 6, width * .96, color);
      start += w;
    });
    h.line([chart(h.phase, 0), chart(h.phase, 1)], green, 1);
    title(h, 'n = 6', 'E[T] = ' + round(total));
    h.label([-4.08, -2.15], '1', blue); h.label([3.78, -2.15], '6', blue);
  },
  'monty-hall-switch'(h) {
    const cursor = 3 * h.phase, active = Math.min(2, Math.floor(cursor));
    for (let row = 0; row < 3; row++) {
      const prize = row + 1, {opened, switched} = doorOutcome(prize), y = 1.22 - row * 1.18;
      for (let col = 1; col <= 3; col++) {
        const x = -2.55 + (col - 1) * 1.8, color = col === opened ? faint : blue;
        h.line([[x - .44, y - .4], [x - .44, y + .4], [x + .44, y + .4], [x + .44, y - .4], [x - .44, y - .4]], color, 1.2);
        if (col === opened) h.line([[x - .3, y - .28], [x + .3, y + .28]], gold);
        if (col === prize) h.dot([x, y], gold, 4);
        if (col === switched) h.line([[x - .33, y - .54], [x + .33, y - .54]], green, 2);
      }
      h.label([2.05, y], switched === prize ? '1' : '0', switched === prize ? green : faint);
    }
    const selectedY = 1.22 - active * 1.18;
    const destination = doorOutcome(active + 1).switched;
    h.dot([-3.65, selectedY], green, 4);
    h.dot([-2.55 + 1.8 * (destination - 1) * (cursor - active), selectedY - .54], green, 3.7);
    for (let door = 1; door <= 3; door++) h.label([-2.65 + (door - 1) * 1.8, 2.2], String(door), blue);
    h.label([2.05, 2.2], 'win', gold); footer(h, 'stay   1/3', 'switch   2/3');
  },
  'system-reliability'(h) {
    const r = h.progress, [series, parallel] = reliability(r);
    const block = (x, y) => {
      const path = [[x - .34, y - .27], [x + .34, y - .27], [x + .34, y + .27], [x - .34, y + .27], [x - .34, y - .27]];
      h.line(path, gold, 1, gold + '45');
    };
    h.line([[-4.05, .95], [-.65, .95]], green); block(-3.05, .95); block(-1.65, .95);
    for (const y of [-1.38, -.48]) {
      h.line([[-4.05, -.93], [-3.6, -.93], [-3.6, y], [-1.1, y], [-1.1, -.93], [-.65, -.93]], blue);
      block(-2.35, y);
    }
    axes(h, rightPanel);
    for (const [index, color] of [[0, green], [1, blue]]) {
      h.curve(u => rightPanel(u, reliability(u)[index]), 0, 1, color);
      h.dot(rightPanel(r, reliability(r)[index]), color, 4);
    }
    title(h, 'r = ' + round(r), 'R'); footer(h, 'Rₛ = ' + round(series), 'Rₚ = ' + round(parallel));
  },
  'lorenz-gini'(h) {
    const transfer = 2 * h.progress, incomes = [2 - transfer, 2, 2, 2, 2 + transfer];
    const {points, gini} = lorenz(incomes);
    axes(h, leftPanel); axes(h, rightPanel);
    incomes.forEach((v, i) => bar(h, leftPanel, (i + .5) / 5, v / 4, .13, i === 4 ? gold : blue));
    const path = points.map(([u, v]) => rightPanel(u, v));
    h.line([...path, rightPanel(0, 0)], green, 1.8, green + '30');
    h.line([rightPanel(0, 0), rightPanel(1, 1)], gold, 1);
    title(h, 'Σx = 10', 'L(u)'); footer(h, 'δ = ' + round(transfer), 'G = ' + round(gini));
  },
  'weibull-hazard'(h) {
    const t = .12 + 1.88 * h.progress;
    axes(h, leftPanel); axes(h, rightPanel);
    for (const [shape, color] of [[.7, blue], [1, gold], [1.7, green]]) {
      const s = x => leftPanel((x - .12) / 1.88, weibull(x, shape).survival);
      const rate = x => rightPanel((x - .12) / 1.88, weibull(x, shape).hazard / 3);
      h.curve(s, .12, 2, color); h.curve(rate, .12, 2, color);
      h.dot(s(t), color, 3); h.dot(rate(t), color, 3);
    }
    title(h, 'S(t)', 'h(t)'); footer(h, 't = ' + round(t), 'k = 0.7, 1, 1.7');
  },
  'quantile-loss'(h) {
    const q = 9 * h.progress;
    const at = u => chart(u / 9, pinballRisk(u) / 3);
    axes(h); h.line([0, ...pinballData, 9].map(at), blue);
    pinballData.forEach(y => h.dot(chart(y / 9, 0), gold, 3));
    h.dot(at(5), green, 4.5); h.dot(at(q), gold, 4.5);
    title(h, 'τ = 0.75', 'q = ' + round(q)); footer(h, 'q* = 5', 'L = ' + round(pinballRisk(q)));
  },
  'bootstrap-mean'(h) {
    const cursor = 27 * h.phase, index = Math.min(26, Math.floor(cursor)), values = resamples[index];
    const bucket = sum(values);
    values.forEach((v, i) => {
      const x = -3.7 + i * 1.2;
      h.line([[x, -.8], [x, -.8 + .76 * v]], blue, 3);
      h.dot([x, -.8 + .76 * v], gold, 5);
      h.label([x - .12, -1.4], String(v), gold);
    });
    axes(h, rightPanel);
    resampleCounts.forEach((count, i) => bar(h, rightPanel, (i + .5) / 7, count / 7, .095, i === bucket ? gold : blue));
    // Fractional progress through the equal-probability list of resamples.
    h.line([[-4.05, 1.4], [-4.05 + 3.5 * h.phase, 1.4]], green, 2);
    title(h, 'x*', 'P*(x̄*)'); footer(h, (index + 1) + '/27', 'x̄* = ' + round(bucket / 3));
  },
  'binomial-likelihood'(h) {
    const p = h.progress, max = countLikelihood(7, 10, .7);
    const at = u => chart(u, countLikelihood(7, 10, u) / max);
    axes(h); h.curve(at, 0, 1, blue);
    h.line([chart(.7, 0), at(.7)], green, 1);
    h.dot(at(.7), green, 4.2); h.dot(at(p), gold, 4.8);
    title(h, 'k/n = 7/10', 'L/Lmax'); footer(h, 'p = ' + round(p), 'L = ' + countLikelihood(7, 10, p).toFixed(3));
  }
};

export const statisticsRenderers = Object.keys(scenes);
export function drawStatistics(helpers) {
  if (!Object.hasOwn(scenes, helpers.id)) return false;
  scenes[helpers.id](helpers);
  return true;
}
