// The comparison and the full guide share the same product descriptions.
const guide = document.querySelector('.nc-article');
const picker = guide.querySelector('.nc-picker');
const task = picker.querySelector('#nc-task');
const sides = [...picker.querySelectorAll('.nc-side')];
const groups = [...guide.querySelectorAll('[data-comparison]')];
const template = guide.querySelector('#nc-output');
const navigation = guide.querySelector('#nc-nav');
const stackControls = guide.querySelector('.nc-stacks');
const toolSlots = guide.querySelectorAll('[data-tool]');
const chosen = new Map();
const advice = new Map([...guide.querySelectorAll('[data-options]')].map(node => [node.dataset.options, node]));

const contents = document.querySelector('.article-toc details');
if (contents) {
  const compact = matchMedia('(max-width: 1023px)');
  const adapt = () => { contents.open = !compact.matches; };
  adapt();
  compact.addEventListener('change', adapt);
}

for (const group of groups) {
  task.add(new Option('', group.dataset.comparison));
  const heading = group.querySelector('h3');
  const row = document.createElement('div');
  row.className = 'nc-group-top';
  heading.before(row);
  row.append(heading, navigation.content.cloneNode(true));
  row.querySelector('a[href="#compare"]').addEventListener('click', () => {
    if (task.value === group.dataset.comparison) return;
    task.value = group.dataset.comparison;
    selectTask();
  });
}

function labelTasks() {
  const language = document.documentElement.dataset.language;
  groups.forEach((group, index) => {
    task.options[index].text = [...group.querySelectorAll('h3 [data-lang]')]
      .filter(node => language === 'both' || node.dataset.lang === language)
      .map(node => node.textContent).join(' / ');
  });
}

function renderProduct(side, item) {
  const output = template.content.cloneNode(true);
  for (const key of ['.nc-name', '.nc-job', '.nc-when']) {
    const cell = item.querySelector(key);
    if (key === '.nc-name') {
      const link = cell.querySelector('a');
      if (link) output.querySelector(key).append(link.cloneNode(true));
      else output.querySelector(key).remove();
    } else {
      const copy = cell.cloneNode(true);
      copy.removeAttribute('role');
      output.querySelector(key).replaceWith(copy);
    }
  }
  side.querySelector('.nc-result').replaceChildren(output);
}

function selectTask() {
  const group = groups[task.selectedIndex];
  const products = [...group.querySelectorAll('.nc-item')];
  const first = Math.max(0, products.indexOf(chosen.get(group.dataset.comparison)));
  const selected = [first, first === 0 ? 1 : 0];
  function showAdvice() {
    // Keys follow the order in the article, regardless of which side was changed.
    const key = [...selected].sort((a, b) => a - b)
      .map(i => products[i].querySelector('.nc-name').textContent).join('|');
    const note = advice.get(key) || group.querySelector('p');
    picker.querySelector('.nc-verdict div').replaceChildren(note.cloneNode(true));
  }
  sides.forEach((side, index) => {
    const select = side.querySelector('select');
    select.replaceChildren(...products.map(item => new Option(item.querySelector('.nc-name').textContent)));
    select.selectedIndex = selected[index];
    renderProduct(side, products[selected[index]]);
    select.onchange = () => {
      const other = 1 - index;
      if (select.selectedIndex === selected[other]) {
        // Swapping keeps the two choices distinct even in a group of two.
        selected[other] = selected[index];
        sides[other].querySelector('select').selectedIndex = selected[other];
        renderProduct(sides[other], products[selected[other]]);
      }
      selected[index] = select.selectedIndex;
      renderProduct(side, products[selected[index]]);
      showAdvice();
    };
  });
  picker.querySelector('.nc-more').href = '#' + group.dataset.comparison;
  showAdvice();
}

function selectStack() {
  const stack = stackControls.querySelector(':checked').value;
  chosen.clear();
  for (const group of groups) {
    const item = group.querySelector(`[data-stacks~="${stack}"]`);
    if (item) chosen.set(group.dataset.comparison, item);
  }
  for (const slot of toolSlots) {
    slot.textContent = chosen.get(slot.dataset.tool).querySelector('.nc-name').textContent;
  }
  for (const note of guide.querySelectorAll('[data-stack-note]')) {
    note.hidden = note.dataset.stackNote !== stack;
  }
  // A board or host comparison is independent of the ASIC flow.
  if (chosen.has(task.value)) selectTask();
}

window.addEventListener('languagechange', labelTasks);
task.addEventListener('change', selectTask);
stackControls.addEventListener('change', selectStack);
labelTasks();
task.value = 'simulators';
selectStack();
stackControls.hidden = false;
picker.hidden = false;
