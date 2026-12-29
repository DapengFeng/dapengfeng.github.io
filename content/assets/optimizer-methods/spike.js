// For equal nonzero current gradients, step ratios are inverse denominator ratios.
const figure = document.querySelector('#spike-history');
const slider = figure.querySelector('input');
const beta = 0.9;
const extraSquare = 10 ** 2 - 1;
const ratios = Array.from({length: 100}, (_, index) => {
  const k = index + 1;
  const n = 10 + k;
  const baseline = 1 - beta ** n;
  return {
    ada: Math.sqrt(n / (n + extraSquare)),
    rms: Math.sqrt(baseline / (baseline + (1 - beta) * extraSquare * beta ** k)),
  };
});
const x = i => 44 + i * 304 / (ratios.length - 1);
const y = ratio => 148 - 136 * ratio;
const curves = ['ada', 'rms'];
for (const name of curves) {
  const path = ratios.map((row, i) => x(i).toFixed(2) + ' ' + y(row[name]).toFixed(2)).join('L');
  figure.querySelector('[data-curve="' + name + '"]').setAttribute('d', 'M' + path);
}
function read() {
  const i = slider.valueAsNumber - 1;
  figure.querySelector('label b').textContent = i + 1;
  figure.querySelector('[data-cursor]').setAttribute('d', 'M' + x(i) + ' 12V148');
  const values = figure.querySelectorAll('output b');
  curves.forEach((name, j) => {
    const point = figure.querySelector('[data-point="' + name + '"]');
    const ratio = ratios[i][name];
    point.setAttribute('cx', x(i));
    point.setAttribute('cy', y(ratio));
    values[j].textContent = (ratio * 100).toFixed(1) + '%';
  });
}
slider.addEventListener('input', read);
read();
figure.querySelector('div').hidden = false;
