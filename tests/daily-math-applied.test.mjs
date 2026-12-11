import test from 'node:test';
import assert from 'node:assert/strict';
import {appliedRenderers, drawApplied, shearOrders, orthogonalPair, softThreshold,
  filterResponse, harmonicProduct, fieldSolution} from '../src/scripts/daily-math-applied.js';

const near = (a, b, tol = 1e-9) => assert.ok(Math.abs(a - b) <= tol, a + ' != ' + b);
test('shear order changes a marked corner while preserving area in either order', () => {
  for (const k of [0, .5, 1, -2]) {
    const a = shearOrders([1, 0], k), b = shearOrders([0, 1], k);
    assert.deepEqual(a, [[1, k], [1 + k * k, k]]);
    a.forEach(([x, y], i) => near(x * b[i][1] - y * b[i][0], 1));
  }
});
test('orthogonalization reconstructs the input and produces unit orthogonal vectors', () => {
  for (const angle of [0, .65, 2.4]) {
    const {first, second, input, projection} = orthogonalPair(angle, .85);
    near(Math.hypot(...first), 1); near(Math.hypot(...second), 1);
    near(first[0] * second[0] + first[1] * second[1], 0);
    input.forEach((v, i) => near(v - projection[i], second[i]));
  }
});
test('soft threshold satisfies the subgradient optimality condition', () => {
  for (const x of [-4, -1, -.3, 0, .5, 1, 9]) {
    const z = softThreshold(x, 1);
    if (z === 0) assert.ok(Math.abs(x) <= 1);
    else near(z - x + Math.sign(z), 0);
  }
});
test('filter output satisfies the driven first-order equation at several phases', () => {
  for (const w of [.1, 1, 4]) for (const phase of [0, .35, 2, 3.9]) {
    const {gain, lag} = filterResponse(w);
    near(gain * (w * Math.cos(phase - lag) + Math.sin(phase - lag)), Math.sin(phase));
  }
});
test('cross-mode integrals close and plotted solution slopes solve the differential equation', () => {
  const tau = Math.PI * 2, n = 1024;
  let total = 0;
  for (let k = 0; k < n; k++) total += harmonicProduct(tau * k / n) * tau / n;
  near(total, 0);
  for (const x of [0, .25, 1.8, 2.6]) for (const c of [.35, 1, 1.75]) {
    const h = .00001, slope = (fieldSolution(x + h, c) - fieldSolution(x - h, c)) / (2 * h);
    near(slope, x - fieldSolution(x, c));
  }
});
test('applied scenes draw bounded geometry that changes as time advances', () => {
  function frame(id, time) {
    const points = [];
    function save(point) {
      assert.ok(point.every(Number.isFinite), id);
      assert.ok(Math.abs(point[0]) <= 5.4 && Math.abs(point[1]) <= 3, id + ' outside drawing bounds');
      points.push(point.map(v => v.toFixed(4)));
    }
    const drawn = drawApplied({id, time, progress: (1 - Math.cos(time * .35)) / 2,
      line: vertices => vertices.forEach(save), label: save, dot: save,
      curve: (fn, a, b) => {for (let i = 0; i <= 16; i++) save(fn(a + (b - a) * i / 16));},
      circle: (p, r) => {save([p[0] + r, p[1]]); save([p[0], p[1] + r]);},
      axes: (x, y) => {save([x, 0]); save([0, y]);}});
    assert.ok(drawn && points.length > 5, id);
    return JSON.stringify(points);
  }
  for (const id of appliedRenderers) {
    const frames = [0, .5, 2, 4, 8.98, 12].map(t => frame(id, t));
    assert.equal(new Set(frames).size, frames.length, id);
  }
});
