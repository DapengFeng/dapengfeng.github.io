import {localStore} from './local-store.mjs';
import {categories} from '../config.mjs';
import {digest} from './kernel.mjs';

// Local author instructions are separate from ranked actions and build policies.
const technical = new Set(['math', 'physics', 'systems', 'benchmark', 'biology']);
const subjects = new Set(categories.map(c => c.id));
const slug = /^[a-z0-9][a-z0-9_-]{0,99}$/;
const name = /^[a-z][a-z0-9-]{0,47}$/;
const tagScope = tag => 'tag/' + tag.normalize('NFKC').trim().toLowerCase().replace(/\s+/gu,'-');
const validScope = scope => ['all', 'technical'].includes(scope) || subjects.has(scope) ||
  /^(post|series)\/[a-z0-9][a-z0-9_-]{0,99}$/.test(scope) ||
  /^tag\/[a-z0-9\p{Script=Han}._+#-]{1,80}$/u.test(scope);
const same = (a,b) => a.scope === b.scope && a.key === b.key;
const invalid = () => { throw Error('写作原则格式无效。请按反馈指南只提交提炼后的原则和验收问题。'); };

// Use the same keys as broad editorial advice so the genre wins before
// semantic compression, feedback attribution and review. Keep defaults out
// of the author's private journal and separate from observed preferences.
const genreDefaults = [
  {
    mode:'default', scope:'travel', key:'attention',
    rule:'让读者跟着作者的目光和脚步走。保留散文的长短句、停顿与前后照应，结尾可以停在一个画面上。',
    check:'把开头和结尾连起来读。哪些重现的细节有了新的意味？删去一句，是否也删掉了转场、余味或作者的声音？',
  },
  {
    mode:'default', scope:'travel', key:'visual-evidence',
    rule:'照片留住现场，文字写照片之外的感受。地点和经历以作者提供的材料为准，不虚构见闻。',
    check:'逐张核对地点与相邻文字。哪些细节在照片里看得见，哪些来自作者的回忆？图注有没有说得太满？',
  },
  {
    mode:'default', scope:'technical', key:'reasoning',
    rule:'从问题和约束推到机制，用推导、算例或实测检验关键判断，写清适用边界。',
    check:'读者能否复核从前提到结论的关键一步？换掉哪个条件，判断会改变？',
  },
];

export function writingRules(rows) {
  const defaults = genreDefaults.filter(d => !rows.some(r => same(r,d) && stateOf(r) !== '待验证'));
  return [...defaults, ...rows];
}

export function validateText(text) {
  if (typeof text !== 'string' || text.length > 200 || text.trim().length < 4 ||
      /[\p{Cc}\p{Cf}<>@\x60]|https?:\/\/|\/home\/|\/Users\/|(?:api[_-]?key|token|password)\s*[:=]/iu.test(text)) invalid();
}

function validate(row, stored = false) {
  if (typeof row?.scope !== 'string' || !validScope(row.scope) ||
      typeof row.key !== 'string' || !name.test(row.key)) invalid();
  const keys = ['mode','scope','key'];
  const confirm = !stored && row.mode === 'observe' && !('rule' in row) && !('check' in row);
  if (row.mode !== 'mute' && !confirm) {
    if (!['direct','observe'].includes(row.mode)) invalid();
    validateText(row.rule);
    validateText(row.check);
    keys.push('rule','check');
  }
  if (row.mode === 'observe') {
    if (!subjects.has(row.scope) && !/^(series|tag)\//.test(row.scope)) invalid();
    if (stored) {
      keys.push('sources');
      if (!Array.isArray(row.sources) || !row.sources.length ||
          new Set(row.sources).size !== row.sources.length ||
          row.sources.some(id => typeof id !== 'string' || !/^[0-9a-f]{16}$/.test(id))) invalid();
    } else {
      keys.push('source');
      if (typeof row.source !== 'string' || !slug.test(row.source)) invalid();
    }
  }
  if (Object.keys(row).some(k => !keys.includes(k))) invalid();
}

export function stateOf(row) {
  if (row.mode === 'default') return '文体默认';
  if (row.mode === 'mute') return '停用';
  if (row.mode === 'direct') return '明确要求';
  return row.sources.length >= 2 ? '多篇确认' : '待验证';
}

function scopesOf({category, tags = [], series, slug:post}) {
  if (!subjects.has(category) || (series && (typeof series.id !== 'string' || !slug.test(series.id))) ||
      !Array.isArray(tags) || (post && !slug.test(post))) invalid();
  return ['all', technical.has(category) && 'technical', category, ...tags.map(tagScope).reverse(),
    series && 'series/' + series.id, post && 'post/' + post].filter(Boolean);
}

export function forManuscript(rows, post) {
  const scopes = scopesOf(post);
  const selected = new Map();
  for (const scope of scopes) {
    for (const row of rows) {
      if (row.scope !== scope || stateOf(row) === '待验证') continue;
      if (row.mode === 'mute') selected.delete(row.key);
      else selected.set(row.key, row);
    }
  }
  return [...selected.values()].sort((a,b) => scopes.indexOf(b.scope) - scopes.indexOf(a.scope));
}

// Factor repeated text, never the binding. An independent declaration
// can become an exception when its parent changes in a later revision.
export function definitions(rows) {
  return [...Map.groupBy(rows, row => JSON.stringify([row.key,row.rule,row.check])).values()];
}

function pack(rows) {
  const shared = definitions(rows).filter(group => group[0].rule && group.length > 1);
  if (!shared.length) return {version:1, entries:rows};
  const refs = new Map();
  const rules = shared.map((group,index) => {
    for (const row of group) refs.set(row,index);
    const {key,rule,check} = group[0];
    return {key,rule,check};
  });
  const entries = rows.map(row => {
    if (!refs.has(row)) return row;
    const {key,rule,check,...binding} = row;
    return {...binding,ref:refs.get(row)};
  });
  return {version:2,rules,entries};
}

function unpack(data) {
  if (![1,2].includes(data?.version) || !Array.isArray(data.entries)) invalid();
  if (data.version === 2 && !Array.isArray(data.rules)) invalid();
  return data.entries.map(entry => {
    let row = entry;
    if (data.version === 2 && entry && Object.hasOwn(entry,'ref')) {
      const {ref,...binding} = entry;
      const definition = data.rules[ref];
      if (!Number.isInteger(ref) || !definition || Object.keys(definition).sort().join() !== 'check,key,rule' ||
          Object.keys(binding).some(k => !['mode','scope','sources'].includes(k))) invalid();
      row = {...binding,...definition};
    }
    validate(row,true);
    return row;
  });
}

export function principles(root) {
  const {read:list,edit} = localStore(root,'writing',pack,unpack);

  function learn(items, lookup) {
    if (!Array.isArray(items) || !items.length) invalid();
    for (const item of items) validate(item);
    return edit(rows => {
      for (const item of items) {
        const i = rows.findIndex(r => same(r,item));
        const old = rows[i];
        let next = {...item};
        if (item.mode === 'observe') {
          const article = lookup(item.source);
          if (!article || !scopesOf(article).includes(item.scope)) invalid();
          if (!old && !item.rule) invalid();
          if (old && (old.mode !== 'observe' || (item.rule && (old.rule !== item.rule || old.check !== item.check)))) {
            throw Error('同一范围已有不同原则。间接反馈不能覆盖原有要求。');
          }
          if (old) next = {...old};
          delete next.source;
          next.sources = [...new Set([...(old?.sources ?? []),digest(['post',item.source])])].sort();
        }
        if (i < 0) rows.push(next);
        else rows[i] = next;
      }
      return rows;
    });
  }

  function forget(scope,key) {
    return edit(rows => {
      const i = rows.findIndex(r => same(r,{scope,key}));
      if (i < 0) throw Error('没有这条写作原则。');
      rows.splice(i,1);
    });
  }
  function compact() {
    const rows = edit(rows => rows).filter(r => r.mode !== 'mute');
    return {bindings:rows.length, definitions:definitions(rows).length};
  }
  return {list,learn,forget,compact};
}
