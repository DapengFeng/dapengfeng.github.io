import test from 'node:test';
import assert from 'node:assert/strict';
import {drawClassicalGeometry, classicalGeometryRenderers} from '../src/scripts/daily-math-classical-geometry.js';

function frame(id, time) {
  const lines = [], circles = [], dots = [], labels = [];
  assert.ok(drawClassicalGeometry({
    id, time,
    line: (points, color) => lines.push({points, color}),
    dot: p => dots.push(p), circle: (p, r) => circles.push({p, r}),
    label: (p, value) => labels.push([p, value])
  }));
  return {lines, circles, dots, labels};
}
const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1];
const cross = (a, b) => a[0] * b[1] - a[1] * b[0];
const dist = (p, q) => Math.hypot(...sub(p, q));
const length = ([p, q]) => dist(p, q);
const near = (a, b, eps = 1e-9) => assert.ok(Math.abs(a - b) <= eps, `${a} != ${b}`);
const times = [.1, 1.5, 3.2, 5.8, 8.9, 12.3, 19.42];
const check = (id, f) => test(id, () => {for (const t of times) f(frame(id, t));});

check('apollonius-locus', ({dots: [A, B, P], circles: [circle]}) => {
  near(dist(A, P) / dist(B, P), .5);
  near(dist(circle.p, P), circle.r);
});
check('ptolemy-quadrilateral', ({dots: [A, B, C, D], lines}) => {
  near(dist(A, B) * dist(C, D) + dist(B, C) * dist(D, A), dist(A, C) * dist(B, D));
  near(length(lines[6].points) + length(lines[7].points), length(lines[8].points));
});
check('ceva-concurrency', ({lines, dots: [D, E, F, P]}) => {
  const [A, B, C] = lines[0].points;
  for (const [u, v] of [[A, D], [B, E], [C, F]]) near(cross(sub(P, u), sub(v, u)), 0);
  near(dist(B, D) * dist(C, E) * dist(A, F) / (dist(D, C) * dist(E, A) * dist(F, B)), 1);
});
check('napoleon-triangle', ({lines, dots: [A, B, C]}) => {
  near(dist(A, B), dist(B, C));
  near(dist(A, B), dist(C, A));
  for (const {points: [p, q, r]} of lines.slice(0, 3)) {
    near(dist(p, q), dist(q, r));
    near(dist(q, r), dist(r, p));
  }
});
check('nine-point-circle', ({dots, circles: [circle]}) => {
  assert.equal(dots.length, 10);
  dots.slice(1).forEach(p => near(dist(circle.p, p), circle.r));
});
check('rectangle-flag', ({lines, dots: [P]}) => {
  const [A, B, C, D] = lines[0].points;
  near(dist(P, A) ** 2 + dist(P, C) ** 2, dist(P, B) ** 2 + dist(P, D) ** 2);
});
check('arbelos-area', ({lines, circles: [disk]}) => {
  const [A, B] = lines[1].points, [notch, top] = lines[2].points;
  const area = Math.PI / 8 * (dist(A, B) ** 2 - dist(A, notch) ** 2 - dist(notch, B) ** 2);
  near(area, Math.PI * disk.r ** 2);
  near(dist(notch, top), 2 * disk.r);
});
check('reuleaux-width', ({lines, dots: [lo, hi]}) => {
  near(dist(lo, hi), 3.2);
  for (const {points: [a, b]} of lines.slice(3, 5)) near(dot(sub(hi, lo), sub(a, b)), 0);
  const normal = sub(hi, lo);
  for (const arc of lines.slice(0, 3)) for (const p of arc.points) {
    assert.ok(dot(sub(p, lo), normal) >= -1e-8);
    assert.ok(dot(sub(p, hi), normal) <= 1e-8);
  }
});
check('chord-sagitta', ({lines, circles: [circle], dots: [M, O, top]}) => {
  const [A, B] = lines[1].points;
  near(dist(O, A), circle.r);
  near(dist(O, B), circle.r);
  near(dist(M, top), circle.r - Math.sqrt(circle.r ** 2 - dist(A, B) ** 2 / 4));
});
check('astroid-envelope', ({lines, dots: [point]}) => {
  const origin = lines[0].points[1], [A, B] = lines.at(-1).points, [x, y] = sub(point, origin), L = dist(A, B);
  near(x ** (2 / 3) + y ** (2 / 3), L ** (2 / 3));
  near(cross(sub(point, A), sub(B, A)), 0);
  near(dot([x ** (-1 / 3), y ** (-1 / 3)], sub(B, A)), 0);
});
check('ellipse-reflection', ({lines, dots: [F, G, P]}) => {
  const unit = v => v.map(k => k / Math.hypot(...v));
  const [a, b] = lines.at(-1).points, n = unit(sub(b, a));
  const incident = unit(sub(P, F)), outgoing = unit(sub(G, P)), normalComponent = dot(incident, n);
  outgoing.forEach((v, i) => near(v, incident[i] - 2 * normalComponent * n[i]));
});
check('agnesi-construction', ({circles: [circle], dots: [Q, B, P]}) => {
  const d = circle.r * 2, base = circle.p[1] - circle.r;
  near(P[0], B[0]);
  near(P[1], Q[1]);
  near(dist(Q, circle.p), circle.r);
  near((P[1] - base) * (P[0] ** 2 + d ** 2), d ** 3);
});
check('tractrix-tangent', ({dots: [P, T]}) => {
  const a = 1.95, t = (T[0] + 3.05) / a, s = 1 / Math.cosh(t);
  near(dist(P, T), a);
  near(cross(sub(P, T), [Math.tanh(t) ** 2, -s * Math.tanh(t)]), 0);
});
check('cissoid-construction', ({circles: [circle], dots: [O, Q, T, P]}) => {
  const [x, y] = sub(P, O), d = 2 * circle.r;
  near(dist(O, P), dist(Q, T));
  near(dist(Q, circle.p), circle.r);
  near(cross(sub(T, O), sub(P, O)), 0);
  near(y * y * (d - x), x ** 3);
});
check('lemniscate-product', ({dots: [F, G, P]}) => {
  near(dist(F, P) * dist(G, P), dist(F, G) ** 2 / 4);
});
check('spherical-excess', ({circles: [sphere], labels, dots}) => {
  const angle = Number(labels[0][1].split(' = ')[1]), area = Number(labels[1][1].split(' = ')[1]);
  near(area, sphere.r ** 2 * angle, .026);
  dots.forEach(p => assert.ok(dist(p, sphere.p) <= sphere.r + 1e-10));
});

test('every geometric topic has a distinct moving construction and fits the math viewport', () => {
  const distinct = new Set();
  assert.equal(drawClassicalGeometry({id: 'unrelated'}), false);
  for (const id of classicalGeometryRenderers) {
    const first = frame(id, .1);
    distinct.add(JSON.stringify(first));
    assert.notDeepEqual(first.lines, frame(id, 1.3).lines, id);
    for (let t = 0; t < 40; t += .37) {
      const {lines, circles, dots, labels} = frame(id, t);
      const points = [...lines.flatMap(l => l.points), ...dots, ...labels.map(l => l[0])];
      for (const {p: [x, y], r} of circles) points.push([x - r, y - r], [x + r, y + r]);
      for (const [x, y] of points) assert.ok(Math.abs(x) <= 6.49 && Math.abs(y) <= 3.49, `${id}: (${x}, ${y})`);
    }
  }
  assert.equal(distinct.size, 16);
});
