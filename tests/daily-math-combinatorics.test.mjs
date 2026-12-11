import test from 'node:test';
import assert from 'node:assert/strict';
import {
  combinatoricsRenderers, drawCombinatorics, grayWords, dyckWords, conjugate, fourDerangements,
  rotateBeads, hanoiMoves, josephusOrder, sieveEvents, trail, treeParent
} from '../src/scripts/daily-math-combinatorics.js';

const range = n => Array.from({length: n}, (_, i) => i);
const numberOfOnes = i => [...i.toString(2)].filter(b => b === '1').length;

function frame(id, time) {
  const output = {line: [], dot: [], circle: [], label: []};
  const helpers = Object.fromEntries(Object.keys(output).map(key => [key, (...args) => output[key].push(args)]));
  assert.equal(drawCombinatorics({id, time, ...helpers}), true);
  return output;
}

test('the reflected code is a Hamiltonian cycle along cube edges', () => {
  assert.deepEqual([...new Set(grayWords)].sort(), range(8));
  grayWords.forEach((value, i) => assert.equal(numberOfOnes(value ^ grayWords[(i + 1) % 8]), 1));
});

test('Dyck enumeration agrees with small Catalan numbers and never closes an unopened pair', () => {
  for (const [n, count] of [1, 1, 2, 5, 14, 42].entries()) {
    const paths = dyckWords(n);
    assert.equal(new Set(paths.map(p => p.join(','))).size, count);
    for (const p of paths) {
      assert.equal(p.length, 2 * n);
      let h = 0;
      for (const step of p) { h += step; assert.ok(h >= 0); }
      assert.equal(h, 0);
    }
  }
});

test('transposing a Ferrers diagram is a sum-preserving involution', () => {
  assert.deepEqual(conjugate([4, 2, 1]), [3, 2, 1, 1]);
  for (const p of [[6], [1, 1, 1], [6, 4, 4, 2], [3, 2, 1]]) {
    const q = conjugate(p);
    assert.deepEqual(conjugate(q), p);
    assert.equal(q.reduce((a, b) => a + b), p.reduce((a, b) => a + b));
  }
});

test('the nine assignments and six rotation orbits are counted independently', () => {
  assert.equal(new Set(fourDerangements.map(p => p.join(''))).size, 9);
  for (const p of fourDerangements) {
    assert.deepEqual([...p].sort(), [0, 1, 2, 3]);
    assert.ok(p.every((v, i) => v !== i));
  }
  const canonical = n => Math.min(...range(4).map(turn => rotateBeads(n, turn)));
  const representatives = [...new Set(range(16).map(canonical))];
  assert.equal(representatives.length, 6);
  assert.deepEqual(range(4).map(turn => range(16).filter(n => rotateBeads(n, turn) === n).length), [16, 2, 4, 2]);
  assert.deepEqual(representatives, [0, 1, 3, 5, 7, 15]);
});

test('Hanoi uses the top disk every time and transfers the entire stack in the stated number of moves', () => {
  for (const n of [1, 2, 3, 4, 5]) {
    const stack = range(n).map(i => n - i), pegs = [[...stack], [], []];
    const moves = hanoiMoves(n);
    assert.equal(moves.length, 2 ** n - 1);
    for (const [disk, from, to] of moves) {
      assert.equal(pegs[from].pop(), disk);
      assert.ok(!pegs[to].length || pegs[to].at(-1) > disk);
      pegs[to].push(disk);
    }
    assert.deepEqual(pegs, [[], [], stack]);
  }
});

test('counting every second counter gives the closed-form survivor and crosses powers of two', () => {
  assert.deepEqual(josephusOrder(11), [2, 4, 6, 8, 10, 1, 5, 9, 3, 11, 7]);
  for (let n = 1; n <= 100; n++) {
    const order = josephusOrder(n);
    assert.equal(new Set(order).size, n);
    assert.equal(order.at(-1), 2 * (n - 2 ** Math.floor(Math.log2(n))) + 1);
  }
});

test('sieve events mark each composite once by its smallest prime divisor', () => {
  for (let n = 2; n <= 60; n++) {
    const events = sieveEvents(n);
    const expected = [];
    for (let k = 2; k <= n; k++) {
      for (let p = 2; p * p <= k; p++) {
        if (k % p === 0) {expected.push([p, k]); break;}
      }
    }
    assert.deepEqual(events.toSorted((a, b) => a[1] - b[1]), expected);
  }
});

test('the modular grid, divisors of 72 and digit-sum clock agree with their labels', () => {
  for (const x of range(15)) {
    assert.equal((6 * (x % 5) + 10 * (x % 3)) % 15, x);
    const {circle, label} = frame('chinese-remainders', (x + .35) / .8);
    const [point] = circle[0], [textAt] = label[x];
    assert.ok(Math.abs(point[0] - textAt[0] - .18) < 1e-8);
    assert.ok(Math.abs(point[1] - textAt[1] - .12) < 1e-8);
    assert.equal(label[x][1], String(x));
  }
  const divisors = frame('divisor-lattice', 0).label.slice(0,12).map(([, n]) => Number(n));
  assert.deepEqual(divisors.toSorted((a,b) => a-b), range(72).map(i => i+1).filter(i => 72 % i === 0));
  const counts = [0,4,11,13];
  for (const i of range(3)) {
    const {line} = frame('digit-sum-nine', (i+.25)/.48);
    const [ring] = line[0], [path] = line[1];
    assert.deepEqual(path[0], ring[counts[i] % 9]);
    assert.deepEqual(path.at(-1), ring[counts[i+1] % 9]);
  }
  assert.equal(472 % 9, counts[3] % 9);
});

test('Euler trail, odd cycle, augmentation and leaf pruning retain their combinatorial invariants', () => {
  const degree = [0,0,0,0,0], edges = new Set();
  trail.slice(1).forEach((b, i) => {const a=trail[i]; degree[a]++; degree[b]++; edges.add([a,b].sort().join('-'));});
  assert.equal(edges.size, 8);
  assert.deepEqual(degree.flatMap((d,i) => d%2 ? [i] : []), [trail[0], trail.at(-1)]);
  const {dot} = frame('odd-cycle-coloring', 0);
  for (const [start, n] of [[0,4],[5,5]]) {
    const colors = dot.slice(start, start+n).map(([,color]) => color);
    const conflicts = colors.filter((c,i) => c === colors[(i+1)%n]).length;
    assert.equal(conflicts, n%2);
  }
  for (const [t, pairs] of [[0, 2],[1/.19, 3]]) {
    const matched = frame('augmenting-path',t).line.filter(([, , w]) => w === 4);
    assert.equal(matched.length, pairs);
    assert.equal(new Set(matched.flatMap(([ends]) => ends.map(String))).size, pairs * 2);
  }
  assert.ok(treeParent.slice(1).every((p,i) => p >= 0 && p <= i));
  for (const i of range(7)) {
    const f = frame('tree-leaf-pruning', (i+.1)/.62);
    assert.equal(f.line.length, 6-i);
    assert.equal(f.label[0][1], (7-i) + ' V, ' + (6-i) + ' E');
  }
});

test('the nearest repetition word corrects each possible one-bit error', () => {
  for (const x of range(8)) {
    const zeros = numberOfOnes(x), ones = 3 - zeros;
    const labels = frame('hamming-balls', (x+.1)/.65).label.map(([, s]) => s);
    assert.deepEqual(labels.slice(3), [zeros < ones ? '000' : '111', 'd₀ = ' + zeros, 'd₁ = ' + ones]);
    assert.equal(Math.min(zeros, ones) <= 1, true);
  }
});

test('all sixteen diagrams move inside the plotting area between discrete steps', () => {
  assert.equal(combinatoricsRenderers.length,16);
  assert.equal(drawCombinatorics({id:'unknown'}),false);
  for (const id of combinatoricsRenderers) {
    for (const t of [.05, .42, 3.1, 7.45, 12.75, 27.15, 103.4]) {
      const f = frame(id,t);
      assert.notDeepEqual(f,frame(id,t+.05),id);
      const points = [...f.line.flatMap(([ends]) => ends), ...f.dot.map(([p]) => p),
        ...f.label.map(([p]) => p), ...f.circle.flatMap(([[x,y],r]) => [[x-r,y-r],[x+r,y+r]])];
      for (const [x,y] of points) assert.ok(Math.abs(x)<=4.5 && Math.abs(y)<=2.9, id);
    }
  }
});
