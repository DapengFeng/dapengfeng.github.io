import {readFileSync} from 'node:fs';
import {validatePolicy, rank} from './kernel.mjs';
import {createReaderRecommender, readingPairs} from './reader.mjs';

export const policyFile = new URL('policy.json', import.meta.url);
export const policy = validatePolicy(JSON.parse(readFileSync(policyFile, 'utf8')));
export const readingOrderFile = new URL('reading-order.json', import.meta.url);
export const readingOrder = validateReadingOrder(JSON.parse(readFileSync(readingOrderFile, 'utf8')));

export function validateReadingOrder(order) {
  if (order?.version !== 1 || !Array.isArray(order.moves) ||
      Object.keys(order).sort().join() !== 'moves,version') throw Error('Invalid reading order');
  const sources = new Set();
  for (const move of order.moves) {
    if (!move || Object.keys(move).sort().join() !== 'over,promote,source' ||
        !Object.values(move).every(s => typeof s === 'string' && /^[a-z0-9][a-z0-9_-]*$/.test(s)) ||
        new Set(Object.values(move)).size !== 3 || sources.has(move.source)) throw Error('Invalid or duplicate reading move');
    sources.add(move.source);
  }
  return order;
}

export function orderForReader(decision, active = policy, order = readingOrder) {
  const actions = rank(decision, active.rules);
  const move = order.moves.find(m => 'reader/' + m.source === decision.id);
  if (!move || !readingPairs(decision, actions).some(p => p.promote === move.promote && p.over === move.over)) return actions;
  const i = actions.findIndex(a => a.id === move.over);
  return actions.toSpliced(i, 2, actions[i+1], actions[i]);
}

// Builds use only the reviewed, version-controlled rules. Local evidence
// belongs to the CLI and is never read here.
export function siteRecommender(posts, active = policy, order = readingOrder) {
  const rerank = order.moves.length || active.rules.some(r => r.scope.startsWith('reader/'));
  return createReaderRecommender(posts, rerank ? decision => {
    const actions = orderForReader(decision, active, order);
    return actions === decision.actions ? null : actions;
  } : null);
}


// The browser receives only the approved search feature and its bounded lift.
export function searchAttributes(active = policy) {
  return active.rules.filter(r => /^search\/(zh|en)$/.test(r.scope))
    .map(r => ' data-rank-' + r.scope.slice(7) + '="' + r.feature + ':' + r.lift + '"').join('');
}
