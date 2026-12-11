const GREEN = '#c5ec96', CYAN = '#83bec8', GOLD = '#e5bf82', FAINT = '#9ab79d58';
const TAU = 2 * Math.PI;
const origin = [0, 0];
const polar = (r, angle) => [r * Math.cos(angle), r * Math.sin(angle)];
const shift = ([x, y], dx, dy = 0) => [x + dx, y + dy];
const scale = ([x, y], factor) => [x * factor, y * factor];

function complexProduct({time, line, dot, circle, curve, label}) {
  const angle = time * .42, turn = Math.PI / 3;
  const input = polar(1.3, angle), output = polar(2.21, angle + turn);
  circle(origin, 1.3, FAINT); circle(origin, 2.21, FAINT);
  curve(a => polar(.72, a), angle, angle + turn, GOLD, 22);
  for (const [v, color] of [[input, CYAN], [output, GREEN]]) {
    line([origin, v], color, 2.4); dot(v, color, 4);
  }
  label([-4.5, 2.35], 'z', CYAN); label([2.3, 2.35], 'wz', GREEN);
}

export function shearOrders([x, y], k) {
  // H adds k times y to x; V adds k times x to y.
  return [[x + k * y, y + k * (x + k * y)], [x + k * (y + k * x), y + k * x]];
}
function noncommutingShears({progress, line, dot, label}) {
  const k = .15 + .9 * progress, square = [[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]];
  for (const [order, center, color] of [[0, -2.7, GREEN], [1, 1.7, CYAN]]) {
    const place = v => shift(scale(v, .98), center - .8, -1.35);
    line(square.map(place), FAINT);
    const corners = square.map(v => place(shearOrders(v, k)[order]));
    line(corners, color, 2, order ? '#83bec820' : '#c5ec9620'); dot(corners[1], GOLD, 4);
    label([center - .8, 2.45], order ? 'H V' : 'V H', color);
  }
}

function nullspaceFibers({time, line, dot, label}) {
  const motion = Math.sin(time * .48);
  for (const [sum, color] of [[-1.1, CYAN], [0, GOLD], [1.1, GREEN]]) {
    const at = t => [-2.4 + sum / 2 + t, sum / 2 - t];
    line([at(-1.55), at(1.55)], color, 1.5); dot(at(motion), color, 4);
    dot([2.35, 1.35 * sum], color, 4);
  }
  label([-4.45, 2.55], '(x, y)', GOLD); label([1.65, 2.55], 'x + y', GOLD);
}

export function orthogonalPair(angle, parallel) {
  const first = polar(1, angle), second = polar(1, angle + Math.PI / 2);
  const projection = scale(first, parallel), input = shift(second, ...projection);
  return {first, second, projection, input};
}
function gramSchmidt({time, progress, line, dot, label}) {
  const {first, second, projection, input} = orthogonalPair(.38 + .16 * Math.sin(time * .27), .35 + progress);
  const place = v => scale(v, 1.48);
  line([place(scale(first, -1.6)), place(scale(first, 2.1))], FAINT);
  line([origin, place(input)], GOLD, 2.4); line([place(projection), place(input)], CYAN);
  line([origin, place(first)], GREEN, 2.6); line([origin, place(second)], CYAN, 2.6);
  dot(place(projection), GREEN); dot(place(input), GOLD, 4);
  label([-4.5, 2.45], 'q₁, q₂'); label([-4.5, -2.3], 'q₁ · q₂ = 0', CYAN);
}

function rayleighRange({time, line, dot, circle, label}) {
  const angle = time * .45, u = polar(1, angle), value = u[0] ** 2 + 3 * u[1] ** 2;
  const center = [-2.3, 0], tip = shift(scale(u, 1.7), ...center);
  circle(center, 1.7); line([center, tip], CYAN, 2.3); dot(tip, CYAN, 4);
  line([[1, -1.65], [1, 1.65]], FAINT, 3);
  const level = (value - 2) * 1.65;
  dot([1, level], GOLD, 5); label([1.45, level], value.toFixed(2), GOLD);
  label([.35, 1.9], '3'); label([.35, -1.95], '1'); label([-4.2, 2.45], 'u', CYAN);
}

function conditioningGain({progress, line, dot, label}) {
  const epsilon = .1 + .9 * progress;
  const input = .12, output = input / epsilon;
  for (const [x, height, color, name] of [[-2, input, CYAN, 'δb'], [1.5, output, GREEN, 'δx']]) {
    line([[x - .95, -1.35], [x + .95, -1.35]], FAINT);
    const top = -1.35 + 2.65 * height;
    line([[x, -1.35], [x, top]], color, 5); dot([x, top], color, 4);
    label([x - .6, -1.95], name, color);
  }
  label([-4.4, 2.45], 'ε = ' + epsilon.toFixed(2), CYAN);
  label([.2, 2.45], 'κ = ' + (1 / epsilon).toFixed(1), GREEN);
}

function normBalls({time, line, circle, dot, label}) {
  const r = 1.9, direction = polar(1, time * .43);
  const edges = (points, color) => line(points.map(v => scale(v, r)), color, 1.7);
  edges([[1, 0], [0, 1], [-1, 0], [0, -1], [1, 0]], GREEN);
  circle(origin, r, CYAN);
  edges([[1, 1], [-1, 1], [-1, -1], [1, -1], [1, 1]], GOLD);
  const [x, y] = direction.map(Math.abs);
  line([origin, scale(direction, r / Math.max(x, y))], FAINT);
  for (const [norm, color] of [[x + y, GREEN], [1, CYAN], [Math.max(x, y), GOLD]]) {
    dot(scale(direction, r / norm), color, 3.8);
  }
  label([-4.5, 2.45], 'ℓ₁', GREEN); label([-2.9, 2.45], 'ℓ₂', CYAN); label([-1.3, 2.45], 'ℓ∞', GOLD);
}

export const softThreshold = (x, lambda) => Math.sign(x) * Math.max(Math.abs(x) - lambda, 0);
function thresholdMap({time, axes, line, dot, label}) {
  const lambda = .9, x = 2.65 * Math.sin(time * .43), height = softThreshold(x, lambda);
  axes(3.4, 2.25);
  line([[-3, -2.1], [-lambda, 0], [lambda, 0], [3, 2.1]], GREEN, 2.5);
  line([[x, 0], [x, height]], GOLD); dot([x, 0], CYAN); dot([x, height], GOLD, 4.5);
  label([-4.4, 2.5], 'λ = 0.9'); label([1.25, -2.45], 'Sλ(x)', GREEN);
}

export const harmonicProduct = t => Math.sin(t) * Math.sin(2 * t);
function harmonicOrthogonality({progress, line, dot, curve, label}) {
  const at = (t, y) => [-4.15 + 8.3 * t / TAU, 1.6 * y], t = TAU * progress;
  const cuts = [0, Math.PI / 2, Math.PI, 1.5 * Math.PI, TAU];
  line([at(0, 0), at(TAU, 0)], FAINT);
  for (let i = 0; i < 4; i++) {
    const a = cuts[i], b = Math.min(t, cuts[i + 1]);
    if (b <= a) break;
    const pts = Array.from({length: 25}, (_, j) => {const s = a + (b - a) * j / 24; return at(s, harmonicProduct(s));});
    const positive = harmonicProduct((a + b) / 2) > 0;
    line([at(a, 0), ...pts, at(b, 0)], positive ? GREEN : CYAN, 1, positive ? '#c5ec9636' : '#83bec836');
  }
  curve(s => at(s, harmonicProduct(s)), 0, TAU, FAINT); dot(at(t, harmonicProduct(t)), GOLD, 4);
  const integral = .5 * (Math.sin(t) - Math.sin(3 * t) / 3);
  label([-4.3, 2.45], 'sin(t) sin(2t)', GREEN); label([-4.3, -2.3], 'I = ' + integral.toFixed(2), GOLD);
}

function signalShift({time, line, dot, curve, circle, label}) {
  const delay = .5 - .5 * Math.cos(time * .35), center = [2.55, 0];
  const trace = (u, d) => [-4.55 + 4.6 * u, 1.4 * Math.cos(TAU * (u - d))];
  curve(u => trace(u, 0), 0, 1, FAINT); curve(u => trace(u, delay), 0, 1, GREEN);
  dot(trace(delay, delay), GOLD, 4); circle(center, 1.15, FAINT);
  const end = shift(polar(1.15, -TAU * delay), ...center);
  line([center, end], CYAN, 2.5); dot(end, CYAN, 4);
  label([-4.5, 2.45], 'x(t − τ)', GREEN); label([1.6, 2.45], 'k = 1', CYAN);
}

export function filterResponse(omega) {
  return {gain: 1 / Math.hypot(1, omega), lag: Math.atan(omega)};
}
function lowPassGain({progress, line, curve, label}) {
  const omega = .2 + 3.8 * progress, {gain, lag} = filterResponse(omega);
  const at = (s, y) => [-4.25 + 8.5 * s, 1.55 * y];
  line([at(0, 0), at(1, 0)], FAINT);
  curve(s => at(s, Math.sin(2 * TAU * s)), 0, 1, CYAN);
  curve(s => at(s, gain * Math.sin(2 * TAU * s - lag)), 0, 1, GREEN);
  label([-4.3, 2.45], 'ωτ = ' + omega.toFixed(2), CYAN);
  label([.65, 2.45], '|H| = ' + gain.toFixed(2), GREEN);
}

function parsevalEnergy({progress, line, curve, label}) {
  const angle = progress * Math.PI / 2, a = Math.cos(angle), b = Math.sin(angle);
  curve(s => [-4.25 + 8.5 * s, .65 + .98 * (a * Math.sin(TAU * s) + b * Math.sin(2 * TAU * s))], 0, 1, GREEN);
  const split = -4 + 8 * a * a;
  line([[-4, -1.4], [split, -1.4]], CYAN, 7); line([[split, -1.4], [4, -1.4]], GOLD, 7);
  label([-4.2, -2.25], 'a²/2', CYAN); label([1.8, -2.25], 'b²/2', GOLD);
  label([-4.35, 2.5], '⟨f²⟩ = 1/2', GREEN);
}

function telescopingSum({progress, line, dot, label}) {
  const count = 7, at = f => -4.2 + 8.4 * f, baseline = -1.4;
  line([[at(0), baseline], [at(1), baseline]], FAINT);
  for (let k = 1; k <= count; k++) {
    const y = 1.8 - .42 * k;
    line([[at(1 / (k + 1)), y], [at(1 / k), y]], k % 2 ? CYAN : GREEN, 3);
    if (k < count) line([[at(1 / (k + 1)), y], [at(1 / (k + 1)), y - .42]], FAINT);
  }
  const step = progress * count, n = Math.min(count, 1 + Math.floor(step));
  const x = at(1 / n + (step - n + 1) * (1 / (n + 1) - 1 / n));
  line([[x, baseline], [at(1), baseline]], GOLD, 3); dot([x, baseline], GOLD);
  label([-4.4, 2.45], '1/(k+1)       1/k', CYAN); label([-4.3, -2.35], 'n = ' + n);
}

const partial = [0];
for (let k = 1; k <= 15; k++) partial.push(partial[k - 1] + (k % 2 ? 1 : -1) / k);
function alternatingBracket({progress, line, dot, label}) {
  const at = (k, s) => [-4.2 + .59 * (k - 1), -1.8 + 7.3 * (s - .48)];
  const points = partial.slice(1).map((s, i) => at(i + 1, s));
  line(points, FAINT); line([at(1, Math.LN2), at(15, Math.LN2)], CYAN);
  const step = 14 * progress, n = Math.min(14, Math.floor(step) + 1), fraction = step - n + 1;
  const a = points[n - 1], b = points[n];
  line([a, b], GOLD, 2.5);
  dot([a[0] + fraction * (b[0] - a[0]), a[1] + fraction * (b[1] - a[1])], GOLD, 4);
  dot(a, GREEN); dot(b, GREEN); label([-4.35, 2.55], 'Sₙ , Sₙ₊₁', GREEN); label([1.4, 2.55], 'ln 2', CYAN);
}

function eulerStability({progress, line, dot, label}) {
  const h = 1.55 + .55 * progress, ratio = 1 - h;
  const pts = Array.from({length: 9}, (_, k) => [-4 + k, .88 * ratio ** k]);
  line([[-4.25, 0], [4.35, 0]], FAINT);
  line(pts, GREEN, 1.8); pts.forEach(p => dot(p, GREEN, 3.1));
  label([-4.3, 2.45], 'h = ' + h.toFixed(2), GOLD); label([.55, 2.45], '|1−h| = ' + Math.abs(ratio).toFixed(2), CYAN);
}

export const fieldSolution = (x, c) => x - 1 + c * Math.exp(-x);
function slopeField({progress, line, dot, curve, label}) {
  // Keep equal plot scales so segment slopes match solution tangents on screen.
  const at = (x, y) => [-3.1 + 1.55 * x, -.75 + 1.55 * y];
  for (let i = 0; i <= 10; i++) for (let j = 0; j <= 6; j++) {
    const x = i * .26, y = -.7 + j * .42, slope = x - y, dx = .083 / Math.hypot(1, slope);
    line([at(x - dx, y - slope * dx), at(x + dx, y + slope * dx)], FAINT, 1);
  }
  for (const c of [.35, 1, 1.75]) curve(x => at(x, fieldSolution(x, c)), 0, 2.6, c === 1 ? GREEN : CYAN);
  const x = 2.6 * progress, y = fieldSolution(x, 1), slope = x - y;
  line([at(x - .23, y - slope * .23), at(x + .23, y + slope * .23)], GOLD, 2.3);
  dot(at(x, y), GOLD, 4);
  label([1.5, 2.35], 'y′ = x−y', GREEN);
}

const scenes = new Map([
  ['complex-product', complexProduct], ['noncommuting-shears', noncommutingShears],
  ['nullspace-fibers', nullspaceFibers], ['gram-schmidt-basis', gramSchmidt],
  ['rayleigh-range', rayleighRange], ['conditioning-gain', conditioningGain],
  ['norm-balls', normBalls], ['soft-threshold', thresholdMap],
  ['harmonic-orthogonality', harmonicOrthogonality], ['signal-shift', signalShift],
  ['low-pass-gain', lowPassGain], ['parseval-energy', parsevalEnergy],
  ['telescoping-sum', telescopingSum], ['alternating-bracket', alternatingBracket],
  ['euler-stability', eulerStability], ['slope-field', slopeField]
]);
export const appliedRenderers = [...scenes.keys()];
export function drawApplied(options) {
  const scene = scenes.get(options.id);
  if (!scene) return false;
  scene(options);
  return true;
}
