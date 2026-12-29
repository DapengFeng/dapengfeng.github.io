import {digest} from './kernel.mjs';
import {writingVersion} from './feedback.mjs';
import {localStore} from './local-store.mjs';
import {forManuscript, stateOf, validateText} from './principles.mjs';

// This is a derived drafting view. A binding includes its scope even when
// two scopes deliberately share the same acceptance test and feedback.
const pin = r => digest([r.scope, r.mode, writingVersion(r)]);
const active = r => r.mode !== 'mute' && stateOf(r) !== '待验证';
const chars = s => Array.from(s).length;
const parts = g => [g.core, ...g.details];
const groupId = g => digest(parts(g).map(p => [p.pin, p.text]));
const exact = (o,keys) => o && typeof o === 'object' && Object.keys(o).sort().join() === keys;
const invalid = () => { throw Error('请提供 core 与 details，每项需要 scope、key 和 text。完全等价的差异项可用 covered:true 代替 text。'); };

function decode(data) {
  if (data?.version !== 1 || !Array.isArray(data.groups)) invalid();
  const seen = new Set();
  for (const g of data.groups) {
    if (!exact(g,'core,details') || !Array.isArray(g.details) || !g.details.length) invalid();
    for (const p of parts(g)) {
      if (!exact(p,'pin,text') || typeof p.pin !== 'string' || !/^[a-f0-9]{16}$/.test(p.pin) || seen.has(p.pin)) invalid();
      seen.add(p.pin);
      if (p === g.core || p.text !== '') validateText(p.text);
    }
  }
  return data.groups;
}

function eligible(rows, records) {
  const failed = new Set(records.filter(r => r.kind === 'writing' && r.last === 'failure').map(r => r.version));
  return new Map(rows.filter(r => active(r) && !failed.has(writingVersion(r))).map(r => [pin(r),r]));
}

// Scope resolution, review questions and outcome attribution always use the
// originals. Only shorten complete pairs. No summary can activate a rule.
export function draftingView(applicable, groups, records = []) {
  const text = new Map(applicable.map(r => [r,r.rule]));
  const owners = new Map();
  if (!groups.length) return {text,owners};
  const usable = eligible(applicable,records);
  for (const {core,details} of groups) {
    const a = usable.get(core.pin);
    if (!a) continue;
    for (const detail of details) {
      const b = usable.get(detail.pin);
      if (!b || chars(detail.text) >= chars(b.rule) || chars(core.text + detail.text) >= chars(a.rule + b.rule)) continue;
      text.set(a,core.text);
      text.set(b,detail.text);
      owners.set(a,a);
      owners.set(b,a);
    }
  }
  return {text,owners};
}

export function semanticReplay(rows, posts, records, groups) {
  const hits = new Map(groups.map(g => [groupId(g),{articles:0, before:0, after:0}]));
  const byPin = new Map(groups.flatMap(g => parts(g).map(p => [p.pin,groupId(g)])));
  const bindings = new Map(rows.filter(active).map(r => [pin(r),r]));
  const cores = new Set(groups.map(g => g.core.pin));
  const labels = new Map(groups.map(g => [groupId(g),parts(g).map(p => ({row:bindings.get(p.pin),text:p.text}))]));
  const pairs = new Map();
  let affected = 0, before = 0, after = 0;
  for (const post of posts) {
    const applicable = forManuscript(rows,post);
    const {text,owners} = draftingView(applicable,groups,records);
    const used = new Set();
    for (const [r,s] of text) {
      before += chars(r.rule);
      after += chars(s);
      const id = byPin.get(pin(r));
      if (id && owners.has(r)) {
        used.add(id);
        const hit = hits.get(id);
        hit.before += chars(r.rule);
        hit.after += chars(s);
      }
    }
    if (used.size) affected++;
    for (const id of used) hits.get(id).articles++;
    // Co-occurrence supplies examples for the authoring agent, never consent
    // or evidence that two requirements have the same meaning.
    const available = [...eligible(applicable,records)].filter(([p]) => !byPin.has(p) || cores.has(p));
    for (const [i,[a,r]] of available.entries()) {
      for (const [b,s] of available.slice(i+1)) {
        if (cores.has(a) && cores.has(b)) continue;
        const id = [a,b].sort().join('/');
        if (!pairs.has(id)) pairs.set(id,{left:r,right:s,count:0,extend:byPin.get(a) || byPin.get(b)});
        pairs.get(id).count++;
      }
    }
  }
  return {total:posts.length,affected,before,after,hits,labels,pairs:[...pairs.values()].sort((a,b) => b.count-a.count)};
}

function propose(spec, rows, posts, records, groups) {
  if (!exact(spec,'core,details') || !Array.isArray(spec.details) || !spec.details.length) invalid();
  const usable = eligible(rows,records);
  const bind = part => {
    // An explicit assertion of equivalence is distinct from a missing,
    // blank or truncated detail. The core can never be elided.
    const covered = part !== spec.core && exact(part,'covered,key,scope') && part.covered === true;
    if (!covered) {
      if (!exact(part,'key,scope,text')) invalid();
      validateText(part.text);
    }
    const original = rows.find(r => r.scope === part.scope && r.key === part.key);
    if (!original || !usable.has(pin(original))) throw Error('原则不存在、未启用或仍有待复核的失败。');
    return {pin:pin(original),text:covered ? '' : part.text.trim()};
  };
  const group = {core:bind(spec.core),details:spec.details.map(bind).sort((a,b) => a.pin.localeCompare(b.pin))};
  const ids = new Set(parts(group).map(p => p.pin));
  if (ids.size !== parts(group).length) throw Error('同一原则不能重复归组。');
  const id = groupId(group);
  // An extension must repeat the existing core and every previous exception
  // verbatim. A failed preview or apply leaves the old group usable.
  const previous = groups.find(g => g.core.pin === group.core.pin);
  if (previous && parts(previous).some(p => !parts(group).some(q => q.pin === p.pin && q.text === p.text))) {
    throw Error('扩充时须保留原共用写法和全部差异。要改写或删减请先撤销原组。');
  }
  if (groups.some(g => g !== previous && parts(g).some(p => ids.has(p.pin)))) throw Error('这条原则已加入其他压缩组。');
  const core = usable.get(group.core.pin);
  const cases = posts.map(post => ({slug:post.slug,rules:forManuscript(rows,post)}));
  const examples = group.details.map(detail => {
    const row = usable.get(detail.pin);
    const slugs = cases.filter(c => c.rules.includes(core) && c.rules.includes(row)).map(c => c.slug).sort();
    if (!slugs.length) throw Error('找不到同时启用这两条原则的稿件。');
    const before = chars(core.rule + row.rule);
    const after = chars(group.core.text + detail.text);
    if (after >= before || chars(detail.text) >= chars(row.rule)) throw Error('每个组合和局部写法都必须缩短。');
    return {row,text:detail.text,slugs,before,after};
  });
  const token = digest([id,examples.map(e => e.slugs)]);
  return {group,id,token,core,examples};
}

export function semantic(root) {
  const {read:list,edit} = localStore(root,'semantic',groups => ({version:1,groups}),decode);
  function preview(spec,rows,posts,records = []) {
    return propose(spec,rows,posts,records,list());
  }
  function apply(token,spec,rows,posts,records = []) {
    return edit(groups => {
      const plan = propose(spec,rows,posts,records,groups);
      if (plan.token !== token) throw Error('压缩内容、原原则或适用稿件已变，请重新预览。');
      const index = groups.findIndex(g => g.core.pin === plan.group.core.pin);
      if (index < 0) groups.push(plan.group);
      else groups[index] = plan.group;
      return plan.id;
    });
  }
  function undo(id) {
    edit(groups => {
      const i = groups.findIndex(g => groupId(g) === id);
      if (i < 0) throw Error('没有这组语义压缩。');
      groups.splice(i,1);
    });
  }
  function prune(rows) {
    if (!list().length) return;
    const keep = eligible(rows,[]);
    edit(groups => {
      for (let i = groups.length-1; i >= 0; i--) {
        const g = groups[i];
        g.details = g.details.filter(d => keep.has(d.pin));
        if (!keep.has(g.core.pin) || !g.details.length) groups.splice(i,1);
      }
    });
  }
  return {list,preview,apply,undo,prune};
}
