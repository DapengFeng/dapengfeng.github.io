// Compare two write-enable traces under the same saturating arithmetic.
const figure = document.querySelector('#write-pair');
const toggle = figure.querySelector('input');
function replay() {
  const initial = toggle.checked ? 125 : 126;
  const run = pulses => pulses.reduce((weight, enabled) =>
    enabled ? Math.min(127, weight + 1) : weight, initial);
  const a = run([true, true]);
  const b = run([true, false]);
  for (const [key, value] of Object.entries({initial, a, b})) {
    figure.querySelector('[data-weight="' + key + '"]').textContent = value;
  }
  figure.querySelector('output').textContent = 'A = ' + a + ' · B = ' + b;
}
toggle.addEventListener('change', replay);
replay();
toggle.parentElement.hidden = false;
