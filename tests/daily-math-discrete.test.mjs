import test from 'node:test';
import assert from 'node:assert/strict';
import {barPairs, euclideanSteps, discreteRenderers, drawDiscreteConstruction} from '../src/scripts/daily-math-discrete.js';

test('two separator positions enumerate every ordered three-way split exactly once', () => {
  for (let stars = 0; stars <= 8; stars++) {
    const sizes = barPairs(stars).map(([a, b]) => [a, b - a - 1, stars + 1 - b]);
    const expected = [];
    for (let first = 0; first <= stars; first++) {
      for (let second = 0; second <= stars - first; second++) expected.push([first, second, stars - first - second]);
    }
    assert.deepEqual(sizes, expected);
  }
  assert.equal(barPairs(5).length, 21);
});

test('division bars retain all common divisors and end at the greatest one', () => {
  for (let a = 1; a <= 30; a++) {
    for (let b = 1; b <= a; b++) {
      const divisors = Array.from({length: b}, (_, i) => i + 1).filter(d => a % d === 0 && b % d === 0);
      const steps = euclideanSteps(a, b);
      assert.deepEqual([steps[0].a, steps[0].b], [a, b]);
      for (const [i, row] of steps.entries()) {
        assert.equal(row.a, row.quotient * row.b + row.remainder);
        assert.ok(row.remainder >= 0 && row.remainder < row.b);
        if (row.remainder) assert.deepEqual([steps[i + 1].a, steps[i + 1].b], [row.b, row.remainder]);
        assert.ok(divisors.every(d => row.remainder % d === 0));
      }
      assert.equal(steps.at(-1).b, divisors.at(-1));
    }
  }
});

function frame(id, time) {
  const drawing = {line: [], dot: [], label: [], circle: []};
  const helpers = Object.fromEntries(Object.keys(drawing).map(name => [name, (...args) => drawing[name].push(args)]));
  assert.ok(drawDiscreteConstruction({id, time, phase: time * .22 % 1, ...helpers}));
  return drawing;
}

test('the dot counts, endpoint degrees and face boundaries agree with their diagrams', () => {
  for (let t = 0; t <= 18; t++) {
    const square = frame('odd-square', t);
    const dots = square.dot.slice(0, -1); // The last dot traces the border.
    const n = Math.sqrt(dots.length);
    assert.ok(Number.isInteger(n));
    assert.equal(dots.filter(([, color]) => color === dots.at(-1)[1]).length, 2 * n - 1);

    const graph = frame('handshake-lemma', t);
    const edges = graph.line.slice(0, -1); // The final line highlights an existing edge.
    for (const [[x, y]] of graph.dot.slice(2)) {
      const degree = edges.filter(([ends]) => ends.some(([vx, vy]) => vx === x && vy === y)).length;
      assert.ok(graph.label.some(([[lx, ly], text]) => lx === x + .12 && ly === y + .18 && text === String(degree)));
    }
    const plane = frame('planar-faces', t);
    const regions = plane.line.filter(([, , , fill]) => fill);
    const edgesOnBoundaries = regions.flatMap(([points]) => points.map((p, i) =>
      [p, points[(i + 1) % points.length]].map(String).sort().join('|')));
    const v = plane.dot.length - 1, e = new Set(edgesOnBoundaries).size, f = regions.length + 1;
    assert.equal(v - e + f, 2);
    assert.equal(plane.label[0][1], `${v} − ${e} + ${f} = 2`);
  }
});

test('the grid, overlapping sets and three boxes show the counts used in the text', () => {
  const lattice = frame('lattice-paths', 1);
  assert.deepEqual(lattice.label.slice(0, -1).map(([, n]) => Number(n)), [1, 1, 1, 1, 1, 2, 3, 4, 1, 3, 6, 10]);
  const venn = frame('inclusion-exclusion', 1);
  const sets = venn.circle.slice(0, 2).map(([[cx, cy], r]) =>
    new Set(venn.dot.map(([p]) => p).filter(([x, y]) => Math.hypot(x - cx, y - cy) < r)));
  assert.deepEqual(sets.map(s => s.size), [6, 5]);
  assert.equal(sets[0].intersection(sets[1]).size, 2);
  assert.equal(sets[0].union(sets[1]).size, 9);
  for (const time of [0, 2, 4]) {
    const boxes = frame('pigeonhole-principle', time);
    const occupancy = boxes.line.map(([path]) => boxes.dot.filter(([[x]]) => x > path[0][0] && x < path[2][0]).length);
    assert.equal(occupancy.reduce((a, b) => a + b), 7);
    assert.equal(Math.max(...occupancy), 3);
  }
});

test('each discrete construction moves between integer steps', () => {
  for (const id of discreteRenderers) assert.notDeepEqual(frame(id, .1), frame(id, .2), id);
  assert.equal(drawDiscreteConstruction({id: 'unknown'}), false);
});
