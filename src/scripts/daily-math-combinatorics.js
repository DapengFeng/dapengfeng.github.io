const green = '#c5ec96', blue = '#83bec8', gold = '#e5bf82', faint = '#9ab79d55';
const range = n => Array.from({length: n}, (_, i) => i);
const between = (a, b, t) => a.map((v, i) => v + t * (b[i] - v));
const word = n => n.toString(2).padStart(3, '0');

function onRing(index, count, radius, cx = 0, cy = 0) {
  const angle = Math.PI * (.5 - 2 * index / count);
  return [cx + radius * Math.cos(angle), cy + radius * Math.sin(angle)];
}

function follow(points, fraction) {
  const distance = fraction * (points.length - 1);
  const i = Math.min(points.length - 2, Math.floor(distance));
  return between(points[i], points[i + 1], distance - i);
}

export const grayWords = range(8).map(i => i ^ (i >> 1));
function grayCode({time, line, dot, label}) {
  const vertex = i => [
    ((i & 1) ? 1.5 : -1.5) + ((i & 4) ? .85 : -.85),
    ((i & 2) ? 1.05 : -1.05) + ((i & 4) ? .55 : -.55)
  ];
  for (const i of range(8)) {
    for (const bit of [1, 2, 4]) if (!(i & bit)) line([vertex(i), vertex(i ^ bit)], faint);
  }
  const walk = [...grayWords, grayWords[0]].map(vertex);
  line(walk, blue, 1.8);
  const t = time * .75, index = Math.floor(t) % 8;
  const a = grayWords[index], b = grayWords[(index + 1) % 8];
  line([vertex(a), vertex(b)], gold, 3);
  grayWords.forEach(i => dot(vertex(i), green));
  dot(between(vertex(a), vertex(b), t % 1), gold, 6);
  label([-2.4, -2.5], word(a) + ' / ' + word(b));
}

export function dyckWords(n) {
  const result = [];
  function visit(steps, up, down) {
    if (down === n) { result.push(steps); return; }
    if (up < n) visit([...steps, 1], up + 1, down);
    if (down < up) visit([...steps, -1], up, down + 1);
  }
  visit([], 0, 0);
  return result;
}

const paths = dyckWords(3);
function dyckPaths({time, line, dot, label}) {
  const t = time * .36, index = Math.floor(t) % paths.length;
  line([[-3.4, -1.45], [3.4, -1.45]], faint);
  const points = [[-3, -1.45]];
  for (const direction of paths[index]) {
    const [x, y] = points.at(-1);
    points.push([x + 1, y + direction * 1.05]);
  }
  line(points, green, 2.5);
  dot(follow(points, t % 1), gold, 5);
  label([-3, -2.45], paths[index].map(d => d === 1 ? '(' : ')').join(''));
  label([1.5, -2.45], (index + 1) + ' / 5', blue);
}

export function conjugate(rows) {
  return range(rows[0]).map(i => rows.filter(width => width > i).length);
}

function partitions({time, line, dot, label}) {
  const rows = [4, 2, 1], cols = conjugate(rows);
  const at = (i, j) => [(i - 1.5) * .95, (1.5 - j) * .95];
  const t = (1 - Math.cos(time * .7)) / 2;
  line([at(-.35, -.35), at(3.35, 3.35)], faint, 1);
  rows.forEach((width, j) => {
    for (const i of range(width)) {
      const origin = at(i, j), reflected = at(j, i);
      line([origin, reflected], faint, 1);
      dot(between(origin, reflected, t), i === j ? gold : green, 5);
    }
  });
  label([-3.75, -2.45], rows.join('+'), green);
  label([.45, -2.45], cols.join('+'), blue);
}

function permutations(items) {
  if (!items.length) return [[]];
  return items.flatMap(item => permutations(items.filter(v => v !== item)).map(tail => [item, ...tail]));
}
export const fourDerangements = permutations(range(4)).filter(p => p.every((v, i) => v !== i));
function derangements({time, line, dot, label}) {
  const t = time * .42, index = Math.floor(t) % fourDerangements.length;
  const x = i => (i - 1.5) * 1.65;
  for (const [i, target] of fourDerangements[index].entries()) {
    const a = [x(i), 1.25], b = [x(target), -1.25];
    line([a, [x(i), -1.25]], faint, 1);
    line([a, b], blue, 1.6);
    dot(a, green, 4); dot(b, blue, 4);
    dot(between(a, b, t % 1), gold, 4);
    label([x(i) - .1, 1.55], String(i + 1), green);
  }
  label([-2.5, -2.4], (index + 1) + ' / 9');
}

export const rotateBeads = (bits, turn) => ((bits << turn) | (bits >> (4 - turn))) & 15;
const necklaces = [...new Set(range(16).map(b => Math.min(...range(4).map(r => rotateBeads(b, r)))))];
function necklaceOrbits({time, circle, dot, label}) {
  const turn = time * .08;
  necklaces.forEach((bits, index) => {
    const cx = (index % 3 - 1) * 2.5, cy = index < 3 ? 1.2 : -1.25;
    circle([cx, cy], .68, faint);
    for (const i of range(4)) dot(onRing(i + 4 * turn, 4, .68, cx, cy), bits & (1 << i) ? gold : blue, 4.5);
  });
  label([-3, -2.6], '(16+2+4+2)/4 = 6', green);
}

export function hanoiMoves(n, from = 0, to = 2, spare = 1) {
  if (n === 0) return [];
  return [...hanoiMoves(n - 1, from, spare, to), [n, from, to], ...hanoiMoves(n - 1, spare, to, from)];
}
const moves = hanoiMoves(3);
function hanoi({time, line, label}) {
  const t = time * .65, i = Math.floor(t) % moves.length;
  const pegs = [[3, 2, 1], [], []], cx = k => (k - 1) * 2.7;
  for (const [, a, b] of moves.slice(0, i)) pegs[b].push(pegs[a].pop());
  const [disk, from, to] = moves[i];
  pegs[from].pop();
  const height = depth => -1.65 + depth * .48;
  function drawDisk(d, [x, y]) {
    const width = .2 + d * .25;
    line([[x - width, y], [x + width, y]], [gold, blue, green][d - 1], 5);
  }
  for (const [k, peg] of pegs.entries()) {
    line([[cx(k), -1.85], [cx(k), .05]], faint);
    line([[cx(k) - 1.1, -1.85], [cx(k) + 1.1, -1.85]], faint);
    peg.forEach((d, depth) => drawDisk(d, [cx(k), height(depth)]));
  }
  drawDisk(disk, follow([[cx(from), height(pegs[from].length)], [cx(from), 1.45],
    [cx(to), 1.45], [cx(to), height(pegs[to].length)]], t % 1));
  label([-3.7, 2.05], (i + 1) + ' / 7');
}

export function josephusOrder(n) {
  const active = range(n).map(i => i + 1), order = [];
  let i = 0;
  while (active.length) {
    i = (i + 1) % active.length;
    order.push(active.splice(i, 1)[0]);
  }
  return order;
}
const elimination = josephusOrder(11);
function josephus({time, circle, dot, label}) {
  const t = time * .7, i = Math.floor(t) % elimination.length;
  const removed = elimination.slice(0, i);
  circle([0, 0], 1.8, faint);
  range(11).forEach(k => {
    const p = onRing(k, 11, 1.8);
    dot(p, removed.includes(k + 1) ? faint : green, 5);
    const [x, y] = onRing(k, 11, 2.25);
    label([x - .18, y - .1], String(k + 1), removed.includes(k + 1) ? faint : blue);
  });
  const current = elimination[i];
  circle(onRing(current - 1, 11, 1.8), .32 - .19 * (t % 1), gold);
  label([-.65, -.15], String(current), gold);
}

export function sieveEvents(limit) {
  const marked = new Set(), events = [];
  for (let p = 2; p * p <= limit; p++) {
    if (marked.has(p)) continue;
    for (let k = p * p; k <= limit; k += p) {
      if (!marked.has(k)) events.push([p, k]);
      marked.add(k);
    }
  }
  return events;
}
const sieve = sieveEvents(30);
function primeSieve({time, dot, circle, label}) {
  const t = time * 1.15, i = Math.floor(t) % sieve.length;
  const [factor, target] = sieve[i], known = new Set(sieve.slice(0, i).map(row => row[1]));
  const at = k => [((k - 1) % 6 - 2.5) * 1.12, (2 - Math.floor((k - 1) / 6)) * .86];
  for (let k = 2; k <= 30; k++) {
    const [x, y] = at(k);
    label([x - .23, y - .12], String(k), known.has(k) ? faint : k === factor ? gold : green);
  }
  circle(at(target), .36, blue);
  dot(between(at(factor), at(target), t % 1), gold, 3.5);
  label([-3.2, -2.5], target + ' = ' + factor + ' × ' + target / factor);
}

function remainders({time, dot, circle, label}) {
  const t = time * .8, value = Math.floor(t) % 15;
  const at = n => [(n % 5 - 2) * 1.32, (1 - n % 3) * 1.12];
  for (const k of range(15)) {
    const [x, y] = at(k);
    label([x - .18, y - .12], String(k), k < value ? blue : green);
  }
  circle(at(value), .42, gold);
  const [x, y] = at(value);
  dot(onRing((t % 1) * 4, 4, .42, x, y), gold, 3.5);
  label([-3, -2.3], value + ' : (' + value % 5 + ', ' + value % 3 + ')');
}

function divisorLattice({time, line, dot, label}) {
  const at = (i, j) => [(i - 1.5) * 1.65, (j - 1) * 1.24];
  const walk = [];
  for (const j of range(3)) {
    for (const i of range(4)) {
      const p = at(i, j);
      if (i < 3) line([p, at(i + 1, j)], blue, 1.4);
      if (j < 2) line([p, at(i, j + 1)], green, 1.4);
      dot(p, green); label([p[0] + .11, p[1] + .17], String(2 ** i * 3 ** j), gold);
      walk.push(at(j % 2 ? 3 - i : i, j));
    }
  }
  const t = (1 - Math.cos(time * .35)) / 2;
  dot(follow(walk, t), gold, 5);
  label([-2.55, -2.25], '72 = 2³ × 3²');
}

function digitSum({time, line, dot, label}) {
  const digits = [4, 7, 2], sums = [0, 4, 11, 13];
  const t = time * .48, i = Math.floor(t) % digits.length;
  const at = remainder => onRing(remainder, 9, 1.65, .9);
  const ring = range(9).map(at);
  line([...ring, ring[0]], faint);
  ring.forEach((p, k) => { dot(p, blue); label([p[0] + .15, p[1] + .12], String(k), blue); });
  const steps = range(digits[i] + 1).map(j => at((sums[i] + j) % 9));
  line(steps, green, 2);
  dot(follow(steps, t % 1), gold, 5);
  label([-3.6, 1.1], '472');
  label([-3.6, -.1], '+' + digits[i], green);
  label([-3.6, -2.45], '13 ≡ 4 (mod 9)', gold);
}

const trailPoints = [[-2.25, -1.35], [-2.25, 1], [0, 2.2], [2.25, 1], [2.25, -1.35]];
export const trail = [0, 1, 2, 3, 1, 4, 3, 0, 4];
function eulerTrail({time, line, dot, label}) {
  const points = trail.map(i => trailPoints[i]);
  line(points, faint);
  const t = time * .72, i = Math.floor(t) % (points.length - 1);
  const marker = between(points[i], points[i + 1], t % 1);
  line([...points.slice(0, i + 1), marker], blue, 2.8);
  trailPoints.forEach((p, k) => dot(p, k === 0 || k === 4 ? gold : green, 4.5));
  dot(marker, gold, 6);
  label([-2.3, -2.5], (i + 1) + ' / 8');
}

function oddCycle({time, line, dot, label}) {
  for (const n of [4, 5]) {
    const at = k => onRing(k, n, 1.35, n === 4 ? -2 : 2);
    const loop = [...range(n), 0].map(at);
    line(loop, faint);
    range(n).forEach(i => dot(loop[i], i % 2 ? blue : green, 5));
    if (n % 2) line([loop.at(-2), loop[0]], gold, 2);
    dot(follow(loop, time * .19 % 1), gold, 4);
    label([n === 4 ? -2.5 : 1.5, -2.25], 'n = ' + n);
  }
}

function augmentingPath({time, line, dot, label}) {
  const points = [[-2.4, 1.1], [-1.2, -.9], [0, 1.1], [1.2, -.9], [2.4, 1.1], [3.6, -.9]];
  const t = time * .19, flipped = Math.floor(t) % 2 === 1;
  for (const i of range(5)) {
    const matched = i % 2 === (flipped ? 0 : 1);
    line([points[i], points[i + 1]], matched ? blue : faint, matched ? 4 : 1.5);
  }
  points.forEach(p => dot(p, green, 4));
  dot(follow(points, t % 1), gold, 5);
  label([-2.4, -2.2], '|M| = ' + (flipped ? 3 : 2));
}

export const treeParent = [-1, 0, 0, 1, 1, 2, 4];
function leafPruning({time, line, dot, circle, label}) {
  const points = [[0,1.9],[-1.5,.65],[1.6,.65],[-2.7,-.85],[-.65,-.6],[2.45,-.85],[-.1,-1.75]];
  const t = time * .62, count = 7 - Math.floor(t) % 7;
  for (let i = 1; i < count; i++) {
    line([points[i], points[treeParent[i]]], i === count - 1 ? gold : blue, 1.8);
  }
  points.slice(0, count).forEach(p => dot(p, green, 4));
  const leaf = count - 1;
  if (leaf) dot(between(points[leaf], points[treeParent[leaf]], t % 1), gold, 5);
  else circle(points[0], .22 + .08 * Math.sin(Math.PI * (t % 1)), gold);
  label([-3, -2.55], count + ' V, ' + (count - 1) + ' E');
}

function hamming({time, line, dot, label}) {
  const t = time * .65, received = Math.floor(t) % 8;
  const bits = word(received), ones = [...bits].filter(b => b === '1').length;
  const output = ones >= 2 ? 1 : 0;
  const at = i => [(i - 1) * 1.2, 1.3];
  for (const i of range(3)) {
    const p = at(i), bit = Number(bits[i]);
    line([p, [0, -.8]], bit === output ? green : faint, 1.8);
    label([p[0] - .1, p[1] + .38], bits[i], bit ? gold : blue);
    dot(between(p, [0, -.8], t % 1), bit ? gold : blue, 4);
  }
  dot([0, -.8], output ? gold : blue, 6);
  label([-.6, -1.7], String(output).repeat(3));
  label([-3.4, -2.5], 'd₀ = ' + ones, blue);
  label([1.35, -2.5], 'd₁ = ' + (3 - ones), gold);
}

const drawings = new Map(Object.entries({
  'gray-code': grayCode, 'dyck-paths': dyckPaths, 'conjugate-partitions': partitions,
  derangements, 'necklace-orbits': necklaceOrbits, 'hanoi-recurrence': hanoi, 'josephus-halving': josephus,
  'prime-sieve': primeSieve, 'chinese-remainders': remainders, 'divisor-lattice': divisorLattice,
  'digit-sum-nine': digitSum, 'eulerian-trail': eulerTrail, 'odd-cycle-coloring': oddCycle,
  'augmenting-path': augmentingPath, 'tree-leaf-pruning': leafPruning, 'hamming-balls': hamming
}));
export const combinatoricsRenderers = [...drawings.keys()];
export function drawCombinatorics(helpers) {
  const draw = drawings.get(helpers.id);
  if (!draw) return false;
  draw(helpers);
  return true;
}
