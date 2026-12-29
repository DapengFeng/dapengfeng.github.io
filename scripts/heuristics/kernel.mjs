// Adapters own eligibility. The kernel can reorder existing actions only.
import {createHash} from 'node:crypto';

export const digest = value => createHash('sha256').update(JSON.stringify(value)).digest('hex').slice(0, 16);
export const scopeOf = d => d.domain + '/' + d.context;

const featuresByDomain = {
  project: /^suite:[a-z0-9-]+$/,
  writing: /^review:[a-z0-9-]+$/,
  reader: /^(same-category|cross-category|no-shared-tags|one-shared-tag|multiple-shared-tags|(low|medium|high)-similarity|same-series|later-part|earlier-part|adjacent-part)$/,
  search: /^(title|tag|description|body)-match$/,
};

export function validatePolicy(policy) {
  if (policy?.version !== 1 || !Array.isArray(policy.rules) ||
      Object.keys(policy).sort().join() !== 'rules,version') throw Error('Unsupported heuristic policy');
  const scopes = new Set();
  for (const rule of policy.rules) {
    if (typeof rule?.scope !== 'string' || !/^((project|writing|reader)\/[a-z0-9-]+|search\/(zh|en))$/.test(rule.scope) ||
        typeof rule.feature !== 'string' || !featuresByDomain[rule.scope.split('/')[0]].test(rule.feature) ||
        ![1,2,3].includes(rule.lift) ||
        scopes.has(rule.scope) || Object.keys(rule).sort().join() !== 'feature,lift,scope') {
      throw Error('Invalid or duplicate heuristic rule');
    }
    scopes.add(rule.scope);
  }
  return policy;
}

export function rank(decision, rules) {
  const rule = rules.find(r => r.scope === scopeOf(decision));
  if (!rule) return decision.actions;
  return decision.actions.map((action, index) => {
    const preferred = action.features.includes(rule.feature);
    // Half a position breaks ties in favor of the promoted item.
    return {action, priority: index - (preferred ? rule.lift + 0.5 : 0)};
  }).sort((a,b) => a.priority - b.priority).map(row => row.action);
}

// Keep only identifiers and features. No article text, prompts, logs or paths.
export function observation({decision, choice}, origin = decision.id) {
  const {domain, context, actions} = decision;
  if (!actions.some(a => a.id === choice)) throw Error('Choice must belong to the current candidates');
  const group = digest([domain, origin]);
  return {group, decision:{domain, context,
    actions:actions.map(a => ({id:a.id, features:a.features}))}, choice};
}

function position(example, rules) {
  const i = rank(example.decision, rules).findIndex(a => a.id === example.choice);
  if (i === -1) throw Error('Unreplayable feedback');
  return i + 1;
}

// Average reciprocal rank within each source first, so one article with
// several editorial links has the same influence as a single-link article.
function evaluate(rows, rules, previous) {
  const groups = new Map();
  let regressions = 0;
  for (const row of rows) {
    const after = position(row, rules);
    if (after > Math.min(position(row, previous), position(row, []))) regressions++;
    if (!groups.has(row.group)) groups.set(row.group, []);
    groups.get(row.group).push(1 / after);
  }
  const mean = values => values.reduce((a,b) => a + b, 0) / values.length;
  return {sources:groups.size, mrr:mean([...groups.values()].map(mean)), regressions};
}

export function replay(policy, evidence, preview = []) {
  validatePolicy(policy);
  const scopes = Map.groupBy(evidence, row => scopeOf(row.decision));
  for (const {scope} of policy.rules) if (!scopes.has(scope)) scopes.set(scope, []);
  return [...scopes].sort(([a],[b]) => a.localeCompare(b)).map(([scope, rows]) => {
    const groups = [...new Set(rows.map(row => row.group))].sort();
    const result = {scope, sources:groups.length, labels:rows.length, eligible:false};
    const active = policy.rules.find(rule => rule.scope === scope);
    if (active && rows.length) result.audit = evaluate(rows, [active], []);
    if (groups.length < 3) return {...result, reason:'至少需要 3 个独立来源'};
    const held = new Set(groups.slice(0, Math.ceil(groups.length / 4)));
    const train = rows.filter(r => !held.has(r.group));
    const check = rows.filter(r => held.has(r.group));
    const current = policy.rules;
    const baseline = evaluate(train, current, current);
    const features = new Set(train.flatMap(r => r.decision.actions.flatMap(a => a.features)));
    let winner;
    for (const lift of [1,2,3]) for (const feature of [...features].sort()) {
      const rule = {scope, feature, lift};
      const fit = evaluate(train, [rule], current);
      if (fit.regressions || fit.mrr <= (winner?.fit.mrr ?? baseline.mrr) + 1e-12) continue;
      winner = {rule, fit};
    }
    if (!winner) return {...result, reason:'拟合集没有无退化的改进'};
    // Evaluate one winner only. A failed check does not trigger a second search.
    const before = evaluate(check, current, current);
    const after = evaluate(check, [winner.rule], current);
    const eligible = !after.regressions && after.mrr > before.mrr + 1e-12;
    // A change to unlabelled recommendations can also invalidate a reviewed preview.
    const affected = preview.filter(d => scopeOf(d) === scope);
    return {...result, ...winner, baseline, before, after, eligible,
      reason:eligible ? '可审阅' : '留出集无增益或存在退化',
      id:digest([policy, scope, rows, winner.rule, affected])};
  });
}

export function promote(policy, evidence, id, preview = []) {
  const found = replay(policy, evidence, preview).find(row => row.eligible && row.id === id);
  if (!found) throw Error('No eligible proposal with this ID. Replay the current evidence first.');
  return validatePolicy({version:1, rules:[
    ...policy.rules.filter(r => r.scope !== found.scope), found.rule
  ].sort((a,b) => a.scope.localeCompare(b.scope))});
}
