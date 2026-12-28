// One shared cue for a statement and the evidence already printed next to it.
(() => {
  const article = document.querySelector('#article-content');
  if (!article) return;
  const groups = new Map();
  const interactive = 'a,button,input,select,textarea,summary,[contenteditable="true"],[role=button]';
  const marker = '[data-trace]';
  let active, column;

  function localized(en, zh) {
    const lang = document.documentElement.dataset.language;
    return lang === 'en' ? en : lang === 'zh' ? zh : `${en} / ${zh}`;
  }

  // The shared language switch updates these attributes after the first render.
  function label(control, en, zh) {
    control.dataset.ariaLabelEn = en;
    control.dataset.ariaLabelZh = zh;
    control.setAttribute('aria-label', localized(en, zh));
  }

  for (const node of article.querySelectorAll(marker)) {
    const key = node.dataset.trace;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(node);
    if (node.matches('span,em,strong,b,mark') && !node.closest(interactive) && !node.querySelector(interactive)) {
      node.classList.add('trace-term');
      node.tabIndex = 0;
    }
    if (node.matches('figure[data-detail]')) {
      const [x,y] = node.dataset.detail.split(/\s+/).map(Number);
      const image = node.querySelector('img');
      if (!image || ![x,y].every(n => n >= 0 && n <= 100)) continue;
      const ring = document.createElement('span');
      ring.className = 'trace-detail';
      ring.ariaHidden = 'true';
      node.append(ring);
      // The original image keeps its dimensions and participates in native lazy loading.
      function align() {
        const rect = image.getBoundingClientRect(), box = node.getBoundingClientRect();
        ring.style.left = rect.left - box.left + rect.width * x/100 + 'px';
        ring.style.top = rect.top - box.top + rect.height * y/100 + 'px';
      }
      const observer = new ResizeObserver(align);
      observer.observe(image);
      observer.observe(node);
    }
  }

  // In the travel essays, let the reader examine the photographer's detail.
  // Fetch the high-resolution file only after a deliberate zoom.
  for (const photo of article.querySelectorAll('figure[data-detail]')) {
    const img=photo.querySelector('img');
    if (!img || img.closest('a, button')) continue;
    const [x,y]=photo.dataset.detail.split(/\s+/).map(Number);
    const button=document.createElement('button');
    button.type='button';
    button.className='photo-focus';
    label(button, 'Inspect photo detail', '查看照片细节');
    button.setAttribute('aria-pressed','false');
    const stage=document.createElement('span');
    stage.className='photo-window';
    stage.style.setProperty('--detail-x',x+'%');
    stage.style.setProperty('--detail-y',y+'%');
    img.before(stage);stage.append(img,button);
    const originalSizes=img.sizes;
    function zoom(on) {
      button.setAttribute('aria-pressed',String(on));
      stage.classList.toggle('is-near',on);
      if (img.srcset) img.sizes=on ? Math.ceil(img.offsetWidth*2.2)+'px' : originalSizes;
    }
    button.addEventListener('click',()=>zoom(!stage.classList.contains('is-near')));
    button.addEventListener('keydown',event=>{if(event.key==='Escape')zoom(false);});
  }

  // Align a single instant across the four response curves of the red cup.
  const traces=article.querySelector('#vision-cell .v-traces');
  if (traces) {
    const cursors=[...traces.querySelectorAll('svg')].map(svg=>{
      const line=document.createElementNS(svg.namespaceURI,'line');
      line.setAttribute('aria-hidden','true');
      line.setAttribute('y1','7');line.setAttribute('y2','106');
      line.setAttribute('stroke','#64432b');line.setAttribute('stroke-width','1.6');
      line.setAttribute('stroke-dasharray','3 3');
      svg.append(line);
      return line;
    });
    const slider=document.createElement('input');
    slider.className='response-time';
    slider.type='range';slider.min='30';slider.max='470';slider.value='240';
    label(slider, 'Time across all four traces', '同步查看四条曲线的时刻');
    // Reuse the final row's responsive plot column, including its narrow layout.
    traces.lastElementChild.append(slider);
    function alignTraces(x) {
      slider.value=String(x);
      const time = slider.valueAsNumber;
      slider.setAttribute('aria-valuetext', time < 135 ? localized('Before the light increase', '增亮前')
        : time < 355 ? localized('Bright interval', '增亮中') : localized('After the light increase', '增亮后'));
      for(const line of cursors) {
        line.setAttribute('x1',slider.value);
        line.setAttribute('x2',slider.value);
      }
    }
    slider.addEventListener('input',()=>alignTraces(+slider.value));
    window.addEventListener('languagechange',()=>alignTraces(+slider.value));
    function inspect(event) {
      const svg=event.target.closest('svg');
      const matrix=svg?.getScreenCTM();
      if(matrix) alignTraces(new DOMPoint(event.clientX,event.clientY).matrixTransform(matrix.inverse()).x);
    }
    traces.addEventListener('pointermove',e=>{if(e.pointerType==='mouse')inspect(e);});
    traces.addEventListener('click',inspect);
    alignTraces(+slider.value);
  }

  function light(key) {
    if (active === key) return;
    for (const node of groups.get(active) || []) node.classList.remove('trace-lit');
    active = key;
    for (const node of groups.get(key) || []) node.classList.add('trace-lit');
  }

  // Use a column label only for plain tables. Merged cells need the author's explicit pairing.
  function point(target) {
    const cell = target?.closest('tbody td');
    let header;
    if (cell) {
      const row = cell.closest('table').tHead?.rows[0];
      if (row?.cells.length === cell.parentNode.cells.length &&
          row.parentNode.rows.length === 1 &&
          [...row.cells, ...cell.parentNode.cells].every(c => c.colSpan === 1 && c.rowSpan === 1)) {
        header = row.cells[cell.cellIndex];
      }
    }
    if (column !== header) {
      column?.classList.remove('trace-column');
      header?.classList.add('trace-column');
      column = header;
    }
    light(target?.closest(marker)?.dataset.trace);
  }

  article.addEventListener('pointerover', event => {
    if (event.pointerType === 'mouse' && !event.buttons) point(event.target);
  });
  article.addEventListener('pointerleave', event => {
    if (event.pointerType === 'mouse') point(null);
  });
  article.addEventListener('focusin', event => point(event.target));
  article.addEventListener('focusout', () => point(null));
  document.addEventListener('click', event => {
    if (event.target.closest(interactive) || !window.getSelection()?.isCollapsed) return;
    if (event.pointerType !== 'mouse' && event.target.closest('tbody td')) {
      point(event.target);return;
    }
    if (event.pointerType !== 'mouse') point(null);
    const key = event.target.closest(marker)?.dataset.trace;
    if (!key || !article.contains(event.target)) light(null);
    else if (event.pointerType !== 'mouse') light(key);
  });
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape') point(null);
  });
  window.addEventListener('languagechange', () => point(null));
})();
