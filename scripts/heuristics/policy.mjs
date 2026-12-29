import {readFileSync} from 'node:fs';
import {validatePolicy, rank, scopeOf} from './kernel.mjs';
import {createReaderRecommender} from './reader.mjs';

export const policyFile = new URL('policy.json', import.meta.url);
export const policy = validatePolicy(JSON.parse(readFileSync(policyFile, 'utf8')));

// Builds use only the reviewed, version-controlled rules. Local evidence
// belongs to the CLI and is never read here.
export function siteRecommender(posts, active = policy) {
  const rules = active.rules.filter(r => r.scope.startsWith('reader/'));
  return createReaderRecommender(posts, rules.length ? d =>
    rules.some(r => r.scope === scopeOf(d)) ? rank(d, rules) : null : null);
}


// The browser receives only the approved search feature and its bounded lift.
export function searchAttributes(active = policy) {
  return active.rules.filter(r => /^search\/(zh|en)$/.test(r.scope))
    .map(r => ' data-rank-' + r.scope.slice(7) + '="' + r.feature + ':' + r.lift + '"').join('');
}
