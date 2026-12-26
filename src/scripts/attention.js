// One shared cue for a statement and the evidence already printed next to it.
(() => {
  const article = document.querySelector('#article-content');
  if (!article) return;
  const groups = new Map();
  const interactive = 'a,button,input,select,textarea,summary,[contenteditable="true"],[role=button]';
  const marker = '[data-trace]';
  let active, column;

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
    if (!groups.size || event.target.closest(interactive) || !window.getSelection()?.isCollapsed) return;
    const key = event.target.closest(marker)?.dataset.trace;
    if (!key || !article.contains(event.target)) light(null);
    else if (event.pointerType !== 'mouse') light(key);
  });
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape') point(null);
  });
  window.addEventListener('languagechange', () => point(null));
})();
