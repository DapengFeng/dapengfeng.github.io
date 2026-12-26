// The wire surface has one section per step. Its height is the loss along y alone.
const sequence = (n, fn) => Array.from({length: n}, (_, i) => fn(i));
const polyline = (points, attributes='') =>
  `<polyline points="${points.join(' ')}" fill="none" ${attributes}/>`;
const number = n => String(Number(n.toPrecision(5))).replace('-', '−');

function passages(figure, key) {
  return figure.parentElement.querySelectorAll('span[data-trace="' + key + '"]');
}

function onChoice(container, buttons, initial, draw) {
  // A glance previews a choice. A click or tap remembers it when the pointer leaves.
  let saved = initial;
  for (const [index, button] of buttons.entries()) {
    // Mentioning the rate in the text previews the same trajectory as its control.
    if (button.dataset.trace) {
      for (const phrase of passages(container.closest('figure'), button.dataset.trace)) {
        phrase.addEventListener('pointerenter', e => { if (e.pointerType === 'mouse') draw(index); });
        phrase.addEventListener('pointerleave', e => { if (e.pointerType === 'mouse') draw(saved); });
        phrase.addEventListener('focus', () => draw(index));
        phrase.addEventListener('blur', () => draw(saved));
      }
    }
    button.addEventListener('pointerenter', event => {
      if (event.pointerType === 'mouse') draw(index);
    });
    button.addEventListener('focus', () => draw(index));
    button.addEventListener('click', () => {
      saved = saved === index && initial === -1 ? initial : index;
      buttons.forEach((node,i) => node.setAttribute('aria-pressed', String(i === saved)));
      draw(saved);
    });
  }
  container.addEventListener('pointerleave', () => draw(saved));
  container.addEventListener('focusout', event => {
    if (!container.contains(event.relatedTarget)) draw(saved);
  });
  draw(saved);
}

function valley(figure) {
  const svg = figure.querySelector('svg');
  const buttons = [...figure.querySelectorAll('button')];
  const project = (t,y) => [260 + (t-1)*51 + 44*y, 289 - 42*t - 8.6*y*y];
  // Fine cross-sections and longitudinal lines use the same projection as the samples.
  const sections = sequence(41,i => polyline(
    sequence(121,k => project(i/20,(k-60)*.07)),
    `stroke="${i%20===0 ? '#b0e1b2' : '#6fcb98'}" stroke-opacity="${i%20===0 ? .72 : .18}"`
  ));
  const rails = sequence(43,i => polyline([project(0,(i-21)*.2),project(2,(i-21)*.2)],
    `stroke="#80c891" stroke-opacity="${i===21 ? .8 : .17}"`));
  svg.innerHTML = sections.join('') + rails.join('') + '<g class="valley-route"></g>';
  const route = svg.querySelector('g');
  let previous;
  function draw(index) {
    if (previous === index) return;
    previous = index;
    const factor = 1 - 100 * Number(buttons[index].dataset.rate);
    const ys = [1, factor, factor ** 2];
    const points = ys.map((y,t) => project(t,y));
    route.innerHTML = polyline(points,'stroke="#141d14" stroke-width="6"') +
      polyline(points,'stroke="#ffcd76" stroke-width="3"') +
      points.map(([x,y],t) => `<circle cx="${x}" cy="${y}" r="15" fill="#ffd572" opacity=".13"/>
        <circle cx="${x}" cy="${y}" r="6" stroke="#20190b" fill="#ffda8c" stroke-width="2"/>
        <text x="${x}" y="${y + (t===0 ? 31 : -16)}" text-anchor="middle">y${['₀','₁','₂'][t]}</text>`).join('');
    buttons.forEach((button,i)=>button.classList.toggle('observed', i===index));
    figure.querySelector('output').innerHTML = ys.map((y,t) =>
      '<span>y' + ['₀','₁','₂'][t] + ' = ' + number(y) + '</span>').join('');
  }
  onChoice(figure.querySelector('.valley-rates'),buttons,3,draw);
  figure.hidden = false;
}

// One full gradient per iteration. Store the pre-update loss, including the initial point.
function losses(update) {
  let current = [1,1], previous = current;
  return sequence(61, () => {
    const [x,y] = current;
    const next = current.map((v,i) => update(v,v-previous[i],i ? 100 : 1));
    previous = current;
    current = next;
    return .5 * (x*x + 100*y*y);
  });
}

function compare(figure) {
  const methods = [
    ['GD','#c7e8a2',losses((v,d,l) => v*(1-2*l/101))],
    ['Heavy ball','#ffc377',losses((v,d,l) => v*(1-4*l/121)+81*d/121)],
    ['Nesterov','#87c9ed',losses((v,d,l) => (v+9*d/11)*(1-l/100))]
  ];
  const legend = figure.querySelector('.loss-lines');
  const svg = figure.querySelector('svg');
  const input = figure.querySelector('input');
  const X = t => 66 + 9.8*t, Y = f => 114 - 30*Math.log10(f);
  legend.innerHTML = methods.map(([name,color]) =>
    `<button type="button" style="--method-color:${color}" aria-pressed="false">${name}<b></b></button>`).join('');
  const horizontal = [[1000,'10³'],[1,'1'],[.001,'10⁻³'],[.00001,'10⁻⁵']].map(([v,label]) =>
    `<path d="M66 ${Y(v)}H654" stroke="#3b483b"/><text x="54" y="${Y(v)+6}" text-anchor="end">${label}</text>`);
  const ticks = sequence(7,i => `<text x="${X(10*i)}" y="301" text-anchor="middle">${i*10}</text>`);
  const curves = methods.map(([,color,data],i) =>
    `<g class="run-line" stroke="${color}">${polyline(data.map((v,t)=>[X(t),Y(v)]),
      `stroke-width="3" stroke-dasharray="${['7 5','none','2 4'][i]}" stroke-linecap="round"`)}
      <circle fill="#101310" stroke-width="3" r="5"/></g>`);
  svg.innerHTML = horizontal.join('') + ticks.join('') + '<path class="loss-rule" stroke="#f4f3dd9c" stroke-dasharray="3 4"/>' + curves.join('');
  const keys = [...legend.querySelectorAll('button')];
  const lines = [...svg.querySelectorAll('.run-line')];
  const rule = svg.querySelector('.loss-rule');
  function read(t) {
    figure.querySelector('output').textContent = 't = '+t;
    rule.setAttribute('d',`M${X(t)} 12V270`);
    methods.forEach(([,color,data],i) => {
      keys[i].querySelector('b').textContent = number(data[t]);
      const spot = lines[i].querySelector('circle');
      spot.setAttribute('cx',X(t));
      spot.setAttribute('cy',Y(data[t]));
    });
    input.value = t;
  }
  function highlight(i) {
    lines.forEach((line,j) => {
      line.classList.toggle('run-quiet',i>=0 && j!==i);
      keys[j].classList.toggle('observed',i===j);
    });
  }
  onChoice(legend,keys,-1,highlight);
  const pinned = () => keys.findIndex(k => k.getAttribute('aria-pressed') === 'true');
  function inspect(event) {
    const point = new DOMPoint(event.clientX,event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    const t = Math.max(0,Math.min(60,Math.round((point.x-X(0))/(X(1)-X(0)))));
    const gaps = methods.map(([,color,data]) => Math.abs(Y(data[t])-point.y));
    const gap = Math.min(...gaps);
    highlight(gap<20 ? gaps.indexOf(gap) : pinned());
    read(t);
  }
  svg.addEventListener('pointermove',e=>{ if(e.pointerType==='mouse') inspect(e); });
  svg.addEventListener('click',inspect);
  svg.addEventListener('pointerleave',()=>highlight(pinned()));
  input.addEventListener('input',()=>read(input.valueAsNumber));
  for (const row of figure.parentElement.querySelectorAll('.loss-samples tbody tr')) {
    const inspectStep = () => read(Number(row.cells[0].textContent));
    row.addEventListener('pointerenter', inspectStep);
    if (!row.dataset.trace) continue;
    for (const phrase of passages(figure, row.dataset.trace)) {
      phrase.addEventListener('pointerenter', inspectStep);
      phrase.addEventListener('focus', inspectStep);
    }
  }
  read(input.valueAsNumber);
  figure.hidden = false;
}

valley(document.querySelector('.valley-study'));
compare(document.querySelector('.loss-study'));
