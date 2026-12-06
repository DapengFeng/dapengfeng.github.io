const GREEN = '#c5ec96', GOLD = '#e5bf82', CYAN = '#83bec8', FAINT = '#9ab79d55';

function along(a, b, fraction) {
  return a.map((value, i) => value + (b[i] - value) * fraction);
}

function oddSquare({time, dot, label}) {
  const step = time * .55 + 2;
  const n = 2 + Math.floor(step) % 6;
  const at = (i, j) => [(i - (n - 1) / 2) * .66, (j - (n - 1) / 2) * .66];
  const rim = [];
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const outer = i === n - 1 || j === n - 1;
      dot(at(i, j), outer ? GOLD : GREEN, 4);
    }
    rim.push(at(n - 1, j));
  }
  for (let i = n - 2; i >= 0; i--) rim.push(at(i, n - 1));
  const position = (step % 1) * (rim.length - 1);
  dot(along(rim[Math.floor(position)], rim[Math.ceil(position)], position % 1), CYAN, 5);
  label([-3.3, -2.65], `${n - 1}² + ${rim.length} = ${n}²`);
}

function latticePaths({line, dot, label, phase}) {
  const at = (x, y) => [(x - 1.5) * 2.1, (y - 1) * 1.6];
  const counts = [];
  for (let y = 0; y <= 2; y++) {
    counts.push([]);
    line([at(0, y), at(3, y)], FAINT, 1);
    for (let x = 0; x <= 3; x++) {
      counts[y][x] = x && y ? counts[y][x - 1] + counts[y - 1][x] : 1;
      if (y === 0) line([at(x, 0), at(x, 2)], FAINT, 1);
      dot(at(x, y), GREEN);
      const [px, py] = at(x, y);
      label([px + .14, py + .18], String(counts[y][x]), GREEN);
    }
  }
  const end = at(3, 2);
  for (const [start, color] of [[at(2, 2), GOLD], [at(3, 1), CYAN]]) {
    line([start, end], color, 2);
    dot(along(start, end, phase), color, 5);
  }
  label([-3.15, -2.55], `${counts[2][2]} + ${counts[1][3]} = ${counts[2][3]}`);
}

function inclusionExclusion({circle, dot, label, phase}) {
  const radius = 1.85;
  circle([-1.15, 0], radius, GREEN);
  circle([1.15, 0], radius, CYAN);
  const points = [[-2.2, .5], [-2, -.6], [-1.25, .75], [-1.15, -.55],
    [0, .7], [0, -.7], [1.5, .7], [1.35, -.65], [2.3, 0]];
  let a = 0, b = 0, both = 0;
  for (const [x, y] of points) {
    const left = Math.hypot(x + 1.15, y) < radius;
    const right = Math.hypot(x - 1.15, y) < radius;
    a += Number(left);
    b += Number(right);
    both += Number(left && right);
    dot([x, y], left && right ? GOLD : left ? GREEN : CYAN, 4);
  }
  const index = Math.floor(phase * points.length);
  circle(points[index], .18 + .08 * Math.sin(Math.PI * (phase * points.length % 1)), GOLD);
  label([-2.65, 2.2], 'A', GREEN);
  label([2.2, 2.2], 'B', CYAN);
  label([-3, -2.55], `${a} + ${b} − ${both} = ${a + b - both}`);
}

function handshakes({time, line, dot, label}) {
  const vertices = [[-2.8, .7], [0, 1.85], [2.6, .55], [1.65, -1.55], [-1.9, -1.5]];
  const edges = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 0], [1, 3]];
  const degree = vertices.map(() => 0);
  for (const [a, b] of edges) {
    line([vertices[a], vertices[b]], CYAN, 1.5);
    degree[a]++;
    degree[b]++;
  }
  const step = time * .6;
  const ends = edges[Math.floor(step) % edges.length].map(i => vertices[i]);
  line(ends, GOLD, 2.5);
  const middle = along(...ends, .5);
  for (const end of ends) dot(along(middle, end, step % 1), GOLD, 5);
  vertices.forEach(([x, y], i) => {
    dot([x, y], GREEN, 4);
    label([x + .12, y + .18], String(degree[i]), GREEN);
  });
  label([-3.15, -2.55], `Σ deg = ${degree.reduce((a, b) => a + b)} = 2 × ${edges.length}`);
}

// Choose two separator positions in a row of stars and two bars.
export function barPairs(stars) {
  if (!Number.isSafeInteger(stars) || stars < 0) throw new RangeError('Expected a nonnegative number of stars');
  const pairs = [];
  for (let a = 0; a <= stars; a++) {
    for (let b = a + 1; b < stars + 2; b++) pairs.push([a, b]);
  }
  return pairs;
}

const fiveStarPairs = barPairs(5);
function starsAndBars({time, line, dot, label}) {
  const step = time * .8 + 8;
  const [a, b] = fiveStarPairs[Math.floor(step) % fiveStarPairs.length];
  const colors = [GREEN, CYAN, GOLD];
  for (let i = 0; i < 7; i++) {
    const x = (i - 3) * 1.05;
    if (i === a || i === b) line([[x, .4], [x, 1.45]], '#f0ead4', 3);
    else dot([x, .92], colors[Number(i > a) + Number(i > b)], 5);
  }
  const groups = [a, b - a - 1, 6 - b];
  groups.forEach((size, i) => {
    const x = (i - 1) * 2.8;
    line([[x - 1.1, -.3], [x - 1.1, -1.6], [x + 1.1, -1.6], [x + 1.1, -.3]], colors[i], 1.5);
    label([x - .16, -.95], String(size), colors[i]);
  });
  const scan = -3.15 + (step % 1) * 6.3;
  line([[scan - .1, 1.85], [scan, 1.65], [scan + .1, 1.85]], GREEN, 1.5);
  label([-3.15, -2.55], `${groups.join(' + ')} = 5`);
}

export function euclideanSteps(a, b) {
  if (![a, b].every(Number.isSafeInteger) || a < b || b < 1) throw new RangeError('Expected integers a ≥ b > 0');
  const rows = [];
  while (b > 0) {
    const remainder = a % b;
    rows.push({a, b, quotient: Math.floor(a / b), remainder});
    [a, b] = [b, remainder];
  }
  return rows;
}

const divisions = euclideanSteps(30, 18);
function euclid({time, line, dot, label}) {
  const step = time * .55;
  divisions.forEach(({a, b, quotient, remainder}, i) => {
    const x = n => -3.9 + n * .25;
    const y = 1.45 - 1.55 * i;
    for (let j = 0; j < quotient; j++) {
      line([[x(j * b), y], [x((j + 1) * b), y]], GREEN, 4);
      line([[x(j * b), y - .14], [x(j * b), y + .14]], GREEN, 1);
    }
    line([[x(a - remainder), y - .14], [x(a - remainder), y + .14]], GREEN, 1);
    if (remainder) line([[x(a - remainder), y], [x(a), y]], GOLD, 4);
    label([x(0), y + .32], `${a} = ${quotient} × ${b} + ${remainder}`, CYAN);
    if (i === Math.floor(step) % divisions.length) dot([x((step % 1) * a), y], CYAN, 5);
  });
}

function pigeonhole({time, line, dot, label}) {
  const step = time * .65;
  const extra = Math.floor(step) % 3;
  for (let box = 0; box < 3; box++) {
    const x = (box - 1) * 2.5;
    line([[x - .95, 1.65], [x - .95, -1.45], [x + .95, -1.45], [x + .95, 1.65]], CYAN, 2);
    for (let i = 0; i < 2; i++) dot([x, -.95 + i * .85], GREEN, 6);
    if (box === extra) dot([x, .75 + .5 * (1 - step % 1)], GOLD, 6);
  }
  label([-3.25, -2.55], '7 = 3 × 2 + 1');
}

function planarFaces({time, line, dot, label}) {
  const vertices = [[-3, .35], [-.85, 1.95], [2.65, 1.25], [2.3, -1.5], [-1.8, -1.8]];
  const step = time * .65 + 1;
  const diagonals = Math.floor(step) % 3;
  const faces = [];
  for (let i = 1; i <= diagonals; i++) faces.push([0, i, i + 1]);
  faces.push([0, ...vertices.map((_, i) => i).slice(diagonals + 1)]);
  for (const face of faces) line(face.map(i => vertices[i]), GREEN, 1, '#c5ec961a');
  line([...vertices, vertices[0]], GREEN, 2);
  for (let i = 0; i < diagonals; i++) line([vertices[0], vertices[i + 2]], GOLD, 2);
  for (const point of vertices) dot(point, CYAN, 4);
  const path = faces.at(-1);
  const travel = (step % 1) * path.length;
  const edge = Math.floor(travel);
  dot(along(vertices[path[edge]], vertices[path[(edge + 1) % path.length]], travel % 1), GOLD, 5);
  label([-3.1, -2.55], `5 − ${5 + diagonals} + ${faces.length + 1} = 2`);
}

const drawings = new Map(Object.entries({
  'odd-square': oddSquare,
  'lattice-paths': latticePaths,
  'inclusion-exclusion': inclusionExclusion,
  'handshake-lemma': handshakes,
  'stars-and-bars': starsAndBars,
  'euclidean-algorithm': euclid,
  'pigeonhole-principle': pigeonhole,
  'planar-faces': planarFaces
}));
export const discreteRenderers = [...drawings.keys()];
export function drawDiscreteConstruction(helpers) {
  const draw = drawings.get(helpers.id);
  if (!draw) return false;
  draw(helpers);
  return true;
}
