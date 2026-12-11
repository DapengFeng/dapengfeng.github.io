import {perpendicularFoot, sideMidpoints, triangleCenters} from './daily-math-euclidean.js';

const PI = Math.PI, TAU = 2 * PI;
const GREEN = '#c5ec96', GOLD = '#e5bf82', CYAN = '#83bec8', FAINT = '#9ab79d55';
const add = ([x, y], [u, v]) => [x + u, y + v];
const minus = ([x, y], [u, v]) => [x - u, y - v];
const scale = ([x, y], k) => [x * k, y * k];
const mix = (p, q, k) => add(p, scale(minus(q, p), k));
const polar = (r, t) => [r * Math.cos(t), r * Math.sin(t)];
const perpendicular = ([x, y]) => [-y, x];
const distance = (p, q) => Math.hypot(...minus(p, q));
const closed = pts => [...pts, pts[0]];
const sample = (fn, a, b, count = 48) => Array.from({length: count + 1}, (_, i) => fn(a + (b - a) * i / count));
const wave = time => Math.sin(.38 * time);

function apollonius({time, circle, line, dot, label}) {
  // |P-A| / |P-B| = 1/2 for A=(-1,0), B=(2,0): center (-2,0), radius 2.
  const A = [-1, 0], B = [2, 0], center = [-2, 0], P = add(center, polar(2, .55 + time * .32));
  circle(center, 2, FAINT);
  line([A, P], GREEN, 2.4);
  line([P, B], GOLD, 2.4);
  dot(A, GREEN);
  dot(B, GOLD);
  dot(P, CYAN, 4);
  label([-1.2, -.52], 'A', GREEN);
  label([1.93, -.52], 'B', GOLD);
  label([2.5, 1.2], 'PA / PB', CYAN);
  label([2.5, .55], '1 / 2', CYAN);
}

function ptolemy({time, circle, line, dot, label}) {
  const O = [-1.75, 0], r = 1.95;
  const [A, B, C, D] = [.22, 1.75 + .48 * wave(time), 3.48, 4.95].map(t => add(O, polar(r, t)));
  const values = [distance(A, B) * distance(C, D), distance(B, C) * distance(D, A)];
  circle(O, r, FAINT);
  [[A, B, GREEN], [C, D, GREEN], [B, C, GOLD], [D, A, GOLD], [A, C, CYAN], [B, D, CYAN]].forEach(([p, q, c]) => line([p, q], c, 2));
  [A, B, C, D].forEach((p, i) => {
    dot(p, '#f2efdf', 3);
    const outward = scale(minus(p, O), .19);
    label(add(add(p, outward), [-.11, .03]), 'ABCD'[i], CYAN);
  });
  const start = 1.0, factor = .28;
  line([[start, .7], [start + values[0] * factor, .7]], GREEN, 5);
  line([[start + values[0] * factor, .7], [start + (values[0] + values[1]) * factor, .7]], GOLD, 5);
  line([[start, .13], [start + distance(A, C) * distance(B, D) * factor, .13]], CYAN, 5);
  label([start, 1.24], 'AB·CD + BC·DA', GREEN);
  label([start, -.54], 'AC·BD', CYAN);
}

function ceva({time, line, dot, label}) {
  const A = [-1.7, 2], B = [-3.9, -1.6], C = [1.55, -1.6];
  const a = 1, b = 1.02 + .52 * wave(time), c = .93 + .32 * Math.cos(.33 * time), sum = a + b + c;
  const P = scale(add(add(scale(A, a), scale(B, b)), scale(C, c)), 1 / sum);
  const [D, E, F] = [mix(B, C, c / (b + c)), mix(C, A, a / (a + c)), mix(A, B, b / (a + b))];
  line(closed([A, B, C]), FAINT);
  [[A, D, GREEN], [B, E, GOLD], [C, F, CYAN]].forEach(([p, q, color]) => {
    line([p, q], color, 2);
    dot(q, color, 3);
  });
  dot(P, '#ffffff', 4);
  [[A, 'A', [-.15, .43]], [B, 'B', [-.33, -.39]], [C, 'C', [.08, -.39]],
  [D, 'D', [-.12, -.42]], [E, 'E', [.17, .12]], [F, 'F', [-.38, .12]]].forEach(([p, s, offset]) => label(add(p, offset), s, '#abbda9'));
  label([2.0, 1.3], 'BD/DC ' + (c / b).toFixed(2), GREEN);
  label([2.0, .55], 'CE/EA ' + (a / c).toFixed(2), GOLD);
  label([2.0, -.2], 'AF/FB ' + (b / a).toFixed(2), CYAN);
  label([2.0, -1.15], 'Π = 1', GOLD);
}

function napoleon({time, line, dot}) {
  const corners = [[-1.45, -.6], [1.2, -.6], [-.38 + .45 * wave(time), 1.1]];
  const centers = corners.map((p, i) => {
    const q = corners[(i + 1) % 3], m = mix(p, q, .5);
    const apex = add(m, scale(perpendicular(minus(q, p)), -Math.sqrt(3) / 2));
    line(closed([p, q, apex]), FAINT, 1.3);
    return mix(m, apex, 1 / 3);
  });
  line(closed(corners), CYAN, 1.8);
  line(closed(centers), GREEN, 2.1, '#c5ec9624');
  centers.forEach(p => dot(p, GOLD, 4));
}

function ninePoints({time, circle, line, dot}) {
  const vertices = [[-2.7, -1.3], [2.45, -1.3], [-.65 + .65 * wave(time), 1.98]];
  const {H, O, radius} = triangleCenters(...vertices);
  const midpoints = sideMidpoints(vertices);
  const feet = vertices.map((p, i) => perpendicularFoot(p, vertices[(i + 1) % 3], vertices[(i + 2) % 3]));
  line(closed(vertices), FAINT);
  vertices.forEach((p, i) => line([p, feet[i]], FAINT, 1));
  circle(mix(H, O, .5), radius / 2, GREEN);
  dot(H, '#ffffff', 3);
  midpoints.forEach(p => dot(p, CYAN, 4));
  feet.forEach(p => dot(p, GOLD, 3));
  vertices.forEach(p => dot(mix(p, H, .5), GREEN, 3));
}

function flag({time, line, dot, label}) {
  const [A, B, C, D] = [[-3.85, -1.35], [.65, -1.35], [.65, 1.35], [-3.85, 1.35]];
  const P = [-1.65 + 1.4 * wave(time), .88 * Math.cos(.51 * time)];
  line(closed([A, B, C, D]), FAINT);
  line([[P[0], -1.35], [P[0], 1.35]], FAINT, 1);
  line([[A[0], P[1]], [B[0], P[1]]], FAINT, 1);
  [A, B, C, D].forEach((q, i) => line([P, q], i % 2 ? GOLD : GREEN, 2));
  [A, B, C, D].forEach((p, i) => label(add(p, [[-.33, -.37], [.06, -.37], [.06, .31], [-.33, .31]][i]), 'ABCD'[i], i % 2 ? GOLD : GREEN));
  dot(P, '#ffffff', 4);
  label([1.5, 1.2], 'PA² + PC²', GREEN);
  label([1.5, .56], (distance(P, A) ** 2 + distance(P, C) ** 2).toFixed(2), GREEN);
  label([1.5, -.35], 'PB² + PD²', GOLD);
  label([1.5, -1], (distance(P, B) ** 2 + distance(P, D) ** 2).toFixed(2), GOLD);
}

function arbelos({time, line, circle, dot}) {
  const left = -4, right = 1.2, cut = -1.4 + 1.28 * wave(time), base = -1.15;
  const arch = (a, b) => sample(t => add([(a + b) / 2, base], polar((b - a) / 2, t)), PI, 0);
  const outer = arch(left, right), smaller = [...arch(left, cut), ...arch(cut, right)];
  const h = Math.sqrt((cut - left) * (right - cut));
  line([...outer, ...smaller.reverse()], GREEN, 1.6, '#c5ec9630');
  line([[left, base], [right, base]], FAINT);
  line([[cut, base], [cut, base + h]], GOLD, 2.5);
  const center = [3, base + h / 2];
  circle(center, h / 2, CYAN);
  line([[3, base], [3, base + h]], GOLD, 2.5);
  dot([cut, base + h], GOLD, 3);
}

// Each boundary arc is centered on the opposite corner. In every direction the
// two supports touch a corner and the radius from it, exactly one side apart.
function reuleaux({time, line, dot, label}) {
  const side = 3.2, vertices = [PI / 2, PI / 2 + TAU / 3, PI / 2 + 2 * TAU / 3].map(t => polar(side / Math.sqrt(3), t));
  const normal = polar(1, .23 + time * .31), along = perpendicular(normal);
  const projection = p => p[0] * normal[0] + p[1] * normal[1];
  const candidates = [...vertices];
  for (let i = 0; i < 3; i++) {
    const center = vertices[i], direction = minus(vertices[(i + 1) % 3], center), start = Math.atan2(direction[1], direction[0]);
    line(sample(t => add(center, polar(side, t)), start, start + PI / 3), GREEN, 2);
    for (const sign of [-1, 1]) {
      const p = add(center, scale(normal, sign * side));
      if (vertices.every(v => distance(v, p) <= side + 1e-9)) candidates.push(p);
    }
  }
  candidates.sort((a, b) => projection(a) - projection(b));
  const lo = candidates[0], hi = candidates.at(-1);
  [lo, hi].forEach(p => {
    const foot = scale(normal, projection(p));
    line([add(foot, scale(along, -2.15)), add(foot, scale(along, 2.15))], CYAN, 1.5);
    dot(p, GOLD, 4);
  });
  line([lo, hi], GOLD, 2);
  label([2.85, .2], 'w = s', GOLD);
}

function sagitta({time, line, circle, dot, label}) {
  const O = [-1.65, 0], r = 2, half = .62 + 1.24 * (1 + wave(time)) / 2, offset = Math.sqrt(r * r - half * half);
  const A = add(O, [-half, offset]), B = add(O, [half, offset]), M = add(O, [0, offset]), top = add(O, [0, r]);
  circle(O, r, FAINT);
  line([O, B], FAINT);
  line([A, B], CYAN, 2.6);
  line([O, M], FAINT);
  line([M, top], GOLD, 3);
  dot(M, CYAN, 3);
  dot(O, GREEN, 3);
  dot(top, GOLD, 3);
  label([1.2, .85], 'c = ' + (2 * half).toFixed(2), CYAN);
  label([1.2, -.05], 'h = ' + (r - offset).toFixed(2), GOLD);
}

function astroid({time, line, dot}) {
  const L = 4.4, base = [-2.2, -2.2], at = t => add(base, [L * Math.cos(t) ** 3, L * Math.sin(t) ** 3]);
  const ladder = t => [add(base, [L * Math.cos(t), 0]), add(base, [0, L * Math.sin(t)])];
  const t = .78 + .66 * wave(time);
  line([add(base, [0, L]), base, add(base, [L, 0])], CYAN, 1.5);
  for (let i = 1; i < 14; i++)line(ladder(i * PI / 28), FAINT, 1);
  line(sample(at, 0, PI / 2), GREEN, 2.4);
  line(ladder(t), GOLD, 2.2);
  dot(at(t), '#fff', 4);
}

function reflection({time, line, dot}) {
  const a = 3.35, b = 1.85, c = Math.sqrt(a * a - b * b), at = t => [a * Math.cos(t), b * Math.sin(t)];
  const t = .95 + time * .32, P = at(t), raw = [Math.cos(t) / a, Math.sin(t) / b], normal = scale(raw, 1 / Math.hypot(...raw));
  const F = [-c, 0], G = [c, 0];
  line(sample(at, 0, TAU, 100), FAINT);
  line([F, P], GOLD, 2.2);
  line([P, G], CYAN, 2.2);
  line([add(P, scale(normal, -.95)), add(P, scale(normal, .47))], GREEN, 2);
  dot(F, GOLD, 4);
  dot(G, CYAN, 4);
  dot(P, GREEN, 4);
}

function agnesi({time, line, dot, circle}) {
  const d = 2.25, base = -1.3, x = 3.5 * wave(time), height = u => d ** 3 / (u * u + d * d);
  const y = height(x), B = [x, base + d], Q = [x * y / d, base + y], P = [x, base + y];
  line([[-4.1, base], [4.1, base]], FAINT);
  line([[-4.1, base + d], [4.1, base + d]], FAINT);
  circle([0, base + d / 2], d / 2, FAINT);
  line(sample(u => [u, base + height(u)], -4.1, 4.1, 90), GREEN, 2.2);
  line([[0, base], B], CYAN);
  line([B, P, Q], GOLD, 1.7);
  dot(Q, CYAN);
  dot(B, CYAN);
  dot(P, GOLD, 4);
}

function tractrix({time, line, dot, label}) {
  const a = 1.95, base = [-3.05, -.95], at = t => add(base, [a * (t - Math.tanh(t)), a / Math.cosh(t)]);
  const t = .3 + 2.65 * (1 + wave(time)) / 2, P = at(t), anchor = add(base, [a * t, 0]);
  line([add(base, [-.55, 0]), [3.6, base[1]]], FAINT);
  line(sample(at, 0, 3.3, 80), GREEN, 2.3);
  line([P, anchor], GOLD, 2.4);
  dot(P, GREEN, 4);
  dot(anchor, GOLD, 4);
  label([1.4, 1.23], 'ℓ = 1.95', GOLD);
}

function cissoid({time, line, dot, circle}) {
  const d = 2.65, O = [-1.7, 0], slope = .94 * wave(time);
  const secant = t => add(O, [d / (1 + t * t), d * t / (1 + t * t)]);
  const curve = t => add(O, [d * t * t / (1 + t * t), d * t ** 3 / (1 + t * t)]);
  const Q = secant(slope), T = add(O, [d, d * slope]), P = curve(slope);
  circle(add(O, [d / 2, 0]), d / 2, FAINT);
  line([[O[0] + d, -2.6], [O[0] + d, 2.6]], FAINT);
  line(sample(curve, -1.43, 1.43, 100), GREEN, 2.2);
  line([O, T], FAINT);
  line([Q, T], CYAN, 3);
  line([O, P], GOLD, 3);
  dot(O, '#fff', 3);
  dot(Q, CYAN, 3);
  dot(T, CYAN, 3);
  dot(P, GOLD, 4);
}

function lemniscate({time, line, dot, label}) {
  const c = 2, a = c * Math.SQRT2;
  const at = t => {
    const s = Math.sin(t), x = a * Math.cos(t) / (1 + s * s);
    return [x, x * s];
  };
  const P = at(.6 + time * .37), F = [-c, 0], G = [c, 0];
  line(sample(at, 0, TAU, 130), GREEN, 2);
  line([F, P], CYAN, 2);
  line([P, G], GOLD, 2);
  dot(F, CYAN);
  dot(G, GOLD);
  dot(P, '#fff', 4);
  label([-1.6, -1.95], 'PF₁ · PF₂ = 4', GREEN);
}

function spherical({time, line, dot, circle, label}) {
  const R = 2, O = [-1.55, 0], tilt = .29;
  // Orthographic projection with the pole tilted toward the observer.
  const globe = (lon, lat) => add(O, [R * Math.cos(lat) * Math.sin(lon), R * (Math.sin(lat) * Math.cos(tilt) - Math.cos(lat) * Math.cos(lon) * Math.sin(tilt))]);
  const west = -.9, east = .42 + .50 * wave(time), angle = east - west;
  const side = lon => sample(lat => globe(lon, lat), 0, PI / 2);
  circle(O, R, FAINT);
  line(sample(lon => globe(lon, 0), -PI / 2, PI / 2), FAINT);
  for (const lon of [-1.35, 0, 1.35]) line(side(lon), FAINT, 1);
  const patch = [...side(west), ...side(east).reverse(), ...sample(lon => globe(lon, 0), east, west)];
  line(patch, GREEN, 1.8, '#c5ec962a');
  dot(globe(west, PI / 2), GOLD);
  dot(globe(east, 0), GOLD);
  label([1.25, .85], 'θ = ' + angle.toFixed(2), GOLD);
  label([1.25, .12], 'A = ' + (R * R * angle).toFixed(2), GREEN);
}

const scenes = {
  'apollonius-locus': apollonius, 'ptolemy-quadrilateral': ptolemy, 'ceva-concurrency': ceva,
  'napoleon-triangle': napoleon, 'nine-point-circle': ninePoints, 'rectangle-flag': flag,
  'arbelos-area': arbelos, 'reuleaux-width': reuleaux, 'chord-sagitta': sagitta, 'astroid-envelope': astroid,
  'ellipse-reflection': reflection, 'agnesi-construction': agnesi, 'tractrix-tangent': tractrix,
  'cissoid-construction': cissoid, 'lemniscate-product': lemniscate, 'spherical-excess': spherical
};

export const classicalGeometryRenderers = Object.keys(scenes);
export function drawClassicalGeometry(options) {
  if (!Object.hasOwn(scenes, options.id)) return false;
  scenes[options.id](options);
  return true;
}
