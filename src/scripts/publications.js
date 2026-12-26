// A hover previews a region. Tapping a step holds its focus while the page scrolls.
function preview(area, show, restore) {
  area.addEventListener('pointerenter', e=>{if(e.pointerType==='mouse')show();});
  area.addEventListener('pointerleave',restore);
}
const map=document.querySelector('.pub-map');
if (map) {
  const landscape=map.querySelector('.pub-landscape');
  function highlight(key) {
    const pin=map.querySelector('.pub-pin[data-region="'+key+'"]');
    if(pin) {
      landscape.style.setProperty('--spot',pin.style.getPropertyValue('--x')+' '+pin.style.getPropertyValue('--y'));
    }
    map.classList.toggle('has-focus',!!pin);
    map.querySelectorAll('[data-preview]').forEach(el=>el.hidden=el.dataset.preview!==key);
    map.querySelectorAll('[data-region]').forEach(el=>el.classList.toggle('is-active',el.dataset.region===key));
  }
  for (const link of map.querySelectorAll('[data-region]')) {
    const show=()=>highlight(link.dataset.region), restore=()=>highlight('');
    link.setAttribute('href','#'+link.dataset.region);
    preview(link,show,restore);
    link.addEventListener('focus',show);
    link.addEventListener('blur',restore);
  }
  map.addEventListener('keydown',e=>{if(e.key==='Escape')highlight('');});

  const fields=document.querySelector('.pub-filters'), topics=document.querySelector('.pub-topics');
  const search=fields.querySelector('input'), year=fields.querySelector('[data-year-filter]'), type=fields.querySelector('[data-type-filter]');
  const status=document.querySelector('.pub-status');
  const rows=[...document.querySelectorAll('.pub-row')].map(row=>[row,(row.dataset.alias+' '+row.textContent).toLowerCase()]);
  const filters=[...topics.querySelectorAll('a')];
  fields.hidden=topics.hidden=false;
  function filter() {
    const topic=filters.find(el=>el.hash===location.hash)?.dataset.filter||'all';
    filters.forEach(el=>el.dataset.filter===topic?el.setAttribute('aria-current','true'):el.removeAttribute('aria-current'));
    const keys=search.value.trim().toLowerCase().split(/\s+/);
    let count=0;
    for(const [row,text] of rows) {
      row.hidden=!!((topic!=='all'&&row.dataset.topic!==topic)||(year.value&&row.dataset.year!==year.value)||
        (type.value&&row.dataset.type!==type.value)||keys.some(key=>!text.includes(key)));
      if(!row.hidden)count++;
    }
    status.hidden=count===rows.length;
    status.querySelector('[role]').innerHTML=count?
      LabI18n.bi(count+' '+(count===1?'paper':'papers'),'共 '+count+' 篇'):
      LabI18n.bi('No matches','没有符合条件的论文');
  }
  function clearFields() {search.value=year.value=type.value='';}
  fields.addEventListener('input',filter);
  fields.addEventListener('change',filter);
  status.querySelector('button').addEventListener('click',()=>{
    clearFields();
    history.replaceState(null,'',location.pathname+'#papers');
    filter();
    search.focus({preventScroll:true});
  });
  function route() {
    if(filters.some(el=>el.hash===location.hash)||location.hash==='#papers') {
      filter();
      document.querySelector('#papers').scrollIntoView();
    } else filter();
  }
  map.querySelectorAll('[data-region]').forEach(el=>el.addEventListener('click',()=>{
    clearFields();
    if(el.hash===location.hash)route();
  }));
  window.addEventListener('hashchange',route);
  window.addEventListener('pageshow',filter);
  route();
}
const method=document.querySelector('.pub-method');
if (method) {
  let pinned='';
  const buttons=method.querySelectorAll('[data-step]');
  const parts=method.querySelectorAll('[data-step],[data-section],[data-layer]');
  const caption=method.querySelector('.pub-caption');
  function showStep(key) {
    method.classList.toggle('has-focus',!!key);
    caption.replaceChildren();
    if(key)caption.append(' · ',method.querySelector('[data-section="'+key+'"] .i18n').cloneNode(true));
    parts.forEach(el=>el.classList.toggle('is-active',(el.dataset.step??el.dataset.section??el.dataset.layer)===key));
  }
  function pinStep(key) {
    pinned=key;
    buttons.forEach(el=>el.setAttribute('aria-pressed',String(el.dataset.step===key)));
    showStep(key);
  }
  for(const button of buttons) {
    button.hidden=button.disabled=false;
    button.addEventListener('focus',()=>showStep(button.dataset.step));
    button.addEventListener('blur',()=>showStep(pinned));
  }
  for (const area of method.querySelectorAll('[data-section],[data-layer],.pub-marker')) {
    const key=area.dataset.section??area.dataset.layer??area.dataset.step;
    preview(area,()=>{if(!pinned)showStep(key);},()=>showStep(pinned));
    area.addEventListener('click',e=>{
      if(!e.target.closest('button')&&!window.getSelection().isCollapsed)return;
      pinStep(key===pinned?'':key);
      if(pinned && window.matchMedia('(max-width:800px)').matches) {
        const target=area.matches('[data-section]')?method.querySelector('figure'):method.querySelector('[data-section="'+key+'"]');
        target.scrollIntoView({block:'nearest'});
      }
    });
  }
  document.addEventListener('keydown',e=>{if(e.key==='Escape')pinStep('');});
}
for(const button of document.querySelectorAll('[data-copy-bib]')) {
  button.hidden=false;
  button.addEventListener('click',async()=>{
    const pre=button.parentNode.querySelector('pre'),status=button.nextElementSibling;
    try {
      await navigator.clipboard.writeText(pre.textContent);
      status.innerHTML=LabI18n.bi('Copied','已复制');
    } catch {
      const range=document.createRange();
      range.selectNodeContents(pre);
      const selection=window.getSelection();
      selection.removeAllRanges();
      selection.addRange(range);
      status.innerHTML=LabI18n.bi('Selected for manual copying','已选中，请手动复制');
    }
    setTimeout(()=>status.replaceChildren(),3500);
  });
}

const budget=document.getElementById('keyframe-budget');
if (budget) {
  const slider=budget.querySelector('input');
  const views=[...budget.querySelectorAll('tbody tr')];
  const door=views.at(-1);
  const [doorResult,windowResult]=budget.querySelectorAll('[role="status"] > span');
  function allocate() {
    const loss=slider.valueAsNumber;
    door.querySelector('[data-loss]').textContent=loss.toFixed(2);
    door.querySelector('.pub-bar').style.setProperty('--length',100*loss/Number(slider.max)+'%');
    const losses=views.map(view=>Number(view.querySelector('[data-loss]').textContent));
    const highest=views[losses.indexOf(Math.max(...losses))];
    for(const view of views) {
      view.classList.toggle('has-extra',view===highest);
      view.querySelector('[data-updates]').textContent=view===highest?'2':'1';
    }
    doorResult.hidden=highest!==door;
    windowResult.hidden=highest===door;
  }
  slider.parentElement.hidden=false;
  slider.addEventListener('input',allocate);
  allocate();
}
