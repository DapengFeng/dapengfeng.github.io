import {test} from 'node:test';
import assert from 'node:assert/strict';
import {
  empiricalCount, location, centeredSquares, slopeLoss, rocPoint, pooledRates, hypergeometric,
  waitForThird, couponWaits, doorOutcome, reliability, lorenz, weibull, pinball, resamples,
  countLikelihood, statisticsRenderers, drawStatistics
} from '../src/scripts/daily-math-statistics.js';

const near = (a, b, tolerance = 1e-10) => assert.ok(Math.abs(a - b) < tolerance, a + ' differs from ' + b);
const sum = values => values.reduce((total, value) => total + value, 0);

test('the empirical CDF includes ties at its right-continuous jumps', () => {
  const observed = [2, 1, 8, 2, 5, 4];
  assert.deepEqual([-1, 1, 1.99, 2, 8, 10].map(x => empiricalCount(observed, x)), [0, 1, 1, 3, 6, 6]);
});
test('a moving outlier changes the mean in proportion to its weight and preserves the middle rank', () => {
  for (const x of [4, 6, 16, 24]) {
    assert.deepEqual(location([2, x, 0, 3, 1]), {mean: (6 + x) / 5, median: 2});
  }
  near(location([9, 2, 5, 3]).median, 4);
});
test('enumerating iid pairs reproduces the population variance after Bessel correction', () => {
  for (const p of [0, .17, .5, .94, 1]) {
    let expected = 0;
    for (const a of [0, 1]) for (const b of [0, 1]) {
      const weight = (a ? p : 1 - p) * (b ? p : 1 - p);
      expected += weight * centeredSquares([a, b]);
    }
    near(expected, p * (1 - p));
  }
});
test('a through-origin regression has its quadratic minimum at the normal-equation slope', () => {
  const optimum = .56;
  for (const deviation of [-1, -.2, 0, .1, 1.5]) {
    near(slopeLoss(optimum + deviation), slopeLoss(optimum) + 10 * deviation ** 2);
  }
});
test('inclusive score thresholds visit the empirical ROC vertices in descending score order', () => {
  const thresholds = [1, .88, .76, .67, .55, .41, .31, .22, .12];
  const results = thresholds.map(rocPoint);
  assert.deepEqual(results[0], [0, 0]); assert.deepEqual(results.at(-1), [1, 1]);
  assert.deepEqual(results[1], [0, .25]); assert.deepEqual(results[2], [.25, .25]);
  for (let i = 1; i < results.length; i++) {
    const [dx, dy] = results[i].map((v, j) => v - results[i - 1][j]);
    near(dx + dy, .25);
    assert.ok(dx === 0 || dy === 0);
  }
});
test('changing the mix reverses pooled rates even while both strata favor A', () => {
  for (const weight of [0, .5, 1]) {
    const [a, b] = pooledRates(weight, weight); near(a - b, .1);
  }
  const [a, b] = pooledRates(.1, .9); near(a, .45); near(b, .75);
});
test('without-replacement probabilities match exhaustive counts of draws from a finite urn', () => {
  const counts = Array(5).fill(0);
  for (let a = 0; a < 10; a++) for (let b = a + 1; b < 10; b++) {
    for (let c = b + 1; c < 10; c++) for (let d = c + 1; d < 10; d++) {
      counts[[a, b, c, d].filter(i => i < 4).length]++;
    }
  }
  counts.forEach((count, k) => near(hypergeometric(10, 4, 4, k), count / 210));
});
test('the third-success arrival law sums to one and has mean three independent geometric waits', () => {
  near(waitForThird(2, .5), 0); near(waitForThird(3, .5), .125);
  for (const p of [.28, .6, .82, 1]) {
    const masses = Array.from({length: 180}, (_, t) => waitForThird(t, p));
    near(sum(masses), 1); near(sum(masses.map((mass, t) => t * mass)), 3 / p);
  }
});
test('each coupon stage mean is reciprocal to the remaining fraction of types', () => {
  const waits = couponWaits(6);
  waits.forEach((w, i) => near(w * (6 - i) / 6, 1));
  near(sum(waits), 14.7); near(waits.at(-1) / waits[0], 6);
});
test('the host always opens an eligible door and switching wins exactly twice', () => {
  let wins = 0;
  for (const prize of [1, 2, 3]) {
    const {opened, switched} = doorOutcome(prize);
    assert.ok(opened !== 1 && opened !== prize);
    assert.deepEqual([1, opened, switched].sort(), [1, 2, 3]);
    wins += switched === prize;
  }
  assert.equal(wins, 2);
});
test('independent series and parallel circuits agree with enumeration of the four component states', () => {
  for (const r of [0, .2, .6, .9, 1]) {
    const [series, parallel] = reliability(r);
    near(series, r * r);
    near(parallel, r * r + 2 * r * (1 - r));
  }
});
test('the Lorenz area agrees with the standardized pairwise income gap', () => {
  for (const values of [[0, 2, 2, 2, 4], [2, 2, 2, 2, 2], [2.8, 1.2, 2, 2, 2]]) {
    const {points, gini} = lorenz(values);
    assert.deepEqual(points[0], [0, 0]); near(points.at(-1)[1], 1);
    const gap = sum(values.flatMap(a => values.map(b => Math.abs(a - b))));
    near(gini, gap / (2 * values.length * sum(values)));
  }
});
test('the Weibull hazard is the local logarithmic decay rate of survival', () => {
  const eps = 1e-6;
  for (const shape of [.7, 1, 1.7]) for (const t of [.12, 1, 2]) {
    const {survival, hazard, density} = weibull(t, shape);
    const derivative = (weibull(t + eps, shape).survival - weibull(t - eps, shape).survival) / (2 * eps);
    near(-derivative, density, 1e-9);
    near(-derivative / survival, hazard, 1e-8);
  }
});
test('asymmetric absolute error has the intended cost ratio and empirical quantile minimum', () => {
  near(pinball(6, 5, .75) / pinball(4, 5, .75), 3);
  const risk = q => sum([1, 2, 3, 5, 8].map(y => pinball(y, q, .75)));
  for (let i = 0; i <= 90; i++) if (i !== 50) assert.ok(risk(i / 10) > risk(5));
});
test('all bootstrap tuples are equally represented and the bootstrap distribution centers on the sample mean', () => {
  assert.equal(new Set(resamples.map(values => values.join(','))).size, 27);
  const counts = Array(7).fill(0);
  for (const values of resamples) counts[sum(values)]++;
  assert.deepEqual(counts, [1, 3, 6, 7, 6, 3, 1]);
  near(sum(counts.map((count, s) => s / 3 * count / 27)), 1);
});
test('count likelihood peaks at the observed fraction and normalizes over counts for fixed p', () => {
  for (const p of [0, .2, .7, .8, 1]) {
    near(sum(Array.from({length: 11}, (_, k) => countLikelihood(k, 10, p))), 1);
  }
  for (let i = 0; i <= 100; i++) if (i !== 70) assert.ok(countLikelihood(7, 10, i / 100) < countLikelihood(7, 10, .7));
});
test('all sixteen scenes stay within the diagram frame and generate distinct, changing drawings', () => {
  const allFrames = new Set();
  for (const id of statisticsRenderers) {
    const frames = new Set();
    for (const time of [0, .04, .55, 4.1, 11.2, 72.8]) {
      const points = [];
      const point = p => {
        assert.ok(p.every(Number.isFinite) && Math.abs(p[0]) <= 4.85 && Math.abs(p[1]) <= 2.75, id + ': ' + p);
        points.push(p);
      };
      const drawing = {
        dot: point, label: point, line: path => path.forEach(point),
        curve: (f, a, b) => { for (let j = 0; j <= 50; j++) point(f(a + (b - a) * j / 50)); }
      };
      assert.ok(drawStatistics({id, time, phase: time * .22 % 1, progress: (1 - Math.cos(time * .35)) / 2, ...drawing}));
      const serialized = JSON.stringify(points);
      assert.ok(points.length > 7);
      frames.add(serialized); allFrames.add(serialized);
    }
    assert.equal(frames.size, 6, id);
  }
  assert.equal(allFrames.size, 16 * 6);
  assert.equal(drawStatistics({id: 'missing'}), false);
});
