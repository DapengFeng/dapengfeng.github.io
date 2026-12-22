import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { load } from 'cheerio';

const $ = load(await readFile('content/posts/learning-chip.html', 'utf8'));
const groups = $('.nc-article [data-comparison]');

test('the design map and close-ups link to visible stages without JavaScript', () => {
  assert.equal($('.nc-article section').first().find('h2').attr('id'), 'workflow');
  for (const group of ['nc-front', 'nc-fpga', 'nc-asic']) {
    assert.ok($('.nc-atlas .' + group + ' a').length, group);
  }
  for (const link of $('.nc-atlas a, .nc-detail a')) {
    const fragment = $(link).attr('href');
    assert.match(fragment, /^#[a-z][a-z0-9-]+$/);
    assert.equal($('.nc-article [id="' + fragment.slice(1) + '"]').length, 1, fragment);
    assert.equal($(fragment).closest('template, [hidden]').length, 0, fragment);
    for (const lang of ['en', 'zh']) {
      assert.ok($(link).find('[data-lang="' + lang + '"]').text().trim(), fragment);
    }
  }
  assert.equal($('.nc-article .nc-detail').closest('[hidden], template').length, 0);
});

test('every workflow choice resolves to one product in each mapped task', () => {
  const slots = $('.nc-atlas [data-tool]');
  const stacks = $('.nc-stacks input');
  assert.ok(slots.length && stacks.length > 1);
  assert.equal(stacks.filter('[checked]').length, 1);
  for (const radio of stacks) {
    const key = $(radio).attr('value');
    const note = $('[data-stack-note="' + key + '"]');
    assert.equal(note.length, 1);
    assert.equal(note.is('[hidden]'), !$(radio).is('[checked]'));
    for (const slot of slots) {
      const task = $(slot).attr('data-tool');
      const product = groups.filter('[data-comparison="' + task + '"]')
        .find('.nc-item[data-stacks~="' + key + '"] .nc-name');
      assert.equal(product.length, 1, key + ' / ' + task);
      if ($(radio).is('[checked]')) assert.equal($(slot).text(), product.text());
    }
  }
  assert.equal($('.nc-fpga [data-tool]').length, 0);
});

test('the chip guide can compare distinct options and link to every full comparison', () => {
  const targets = new Set();
  for (const group of groups) {
    const key = $(group).attr('data-comparison');
    assert.ok(!targets.has(key), key);
    targets.add(key);
    assert.equal($(group).find('h3').attr('id'), key);
    const names = $(group).find('.nc-item .nc-name').toArray().map(el => $(el).text().trim());
    assert.ok(names.length >= 2 && names.every(Boolean), key);
    assert.equal(new Set(names).size, names.length, key);
  }
  assert.ok(targets.has($('.nc-more').attr('href').slice(1)));
});

test('every product pair has one bilingual selection note, in guide order', () => {
  const keys = new Set();
  for (const group of groups) {
    const names = $(group).find('.nc-item .nc-name').toArray().map(el => $(el).text().trim());
    for (const [i, name] of names.entries()) {
      for (const other of names.slice(i + 1)) keys.add(name + '|' + other);
    }
  }
  for (const note of $('#nc-advice [data-options]')) {
    const key = $(note).attr('data-options');
    assert.ok(keys.delete(key), 'unmatched or duplicate pair ' + key);
    for (const language of ['en', 'zh']) {
      assert.ok($(note).children('[data-lang="' + language + '"]').text().trim(), key);
    }
  }
  assert.deepEqual([...keys], []);
});

test('each product has a purpose and a selection criterion in both languages without JavaScript', () => {
  for (const group of groups) {
    assert.equal($(group).closest('[hidden], template').length, 0);
    for (const language of ['en', 'zh']) {
      for (const el of $(group).find('h3, p, .nc-item .nc-job, .nc-item .nc-when')) {
        assert.ok($(el).children('[data-lang="' + language + '"]').text().trim(),
          $(group).attr('data-comparison') + ' / ' + language);
      }
    }
  }
});
