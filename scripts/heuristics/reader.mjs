import {curatedRelated} from '../editorial-views.mjs';
import {createRelatedRecommender} from '../related.mjs';

const limit = 10;
const slots = 3;

function action(post, {candidate, shared, content, sameSeries}) {
  const features = [
    post.category === candidate.category ? 'same-category' : 'cross-category',
    shared === 0 ? 'no-shared-tags' : shared === 1 ? 'one-shared-tag' : 'multiple-shared-tags',
    content < 0.15 ? 'low-similarity' : content < 0.4 ? 'medium-similarity' : 'high-similarity',
  ];
  if (sameSeries) {
    const gap = candidate.series.part - post.series.part;
    features.push('same-series', gap > 0 ? 'later-part' : 'earlier-part');
    if (Math.abs(gap) === 1) features.push('adjacent-part');
  }
  return {id: candidate.slug, label: candidate.title, features};
}

function readerPool(posts) {
  const recommend = createRelatedRecommender(posts, {includeSignals: true});
  return post => {
    const locked = curatedRelated(post, posts).map(target => target.slug);
    const ranked = recommend(post, limit + locked.length);
    const actions = ranked.map(item => action(post, item));
    const base = {id: `reader/${post.slug}`, domain: 'reader', context: post.category, title: `接着读 · ${post.slug}`};
    const decision = {...base, locked, actions: actions.filter(a => !locked.includes(a.id)).slice(0, limit)};
    // Replay the unmodified automatic top ten. Curation supplies labels only.
    const baseline = {...base, actions: actions.slice(0, limit)};
    return {decision, baseline, ranked};
  };
}

export function readerDecisions(posts) {
  const pool = readerPool(posts);
  const decisions = [], examples = [];
  let missing = 0, alone = 0;
  for (const post of posts) {
    if (post.draft || post.archiveOnly) continue;
    const {decision, baseline} = pool(post);
    if (decision.locked.length < slots && decision.actions.length) decisions.push(decision);
    missing += decision.locked.filter(id => !baseline.actions.some(a => a.id === id)).length;
    if (baseline.actions.length < 2) {
      if (decision.locked.includes(baseline.actions[0]?.id)) alone++;
      continue;
    }
    for (const {id} of baseline.actions) {
      if (decision.locked.includes(id)) examples.push({decision: baseline, choice: id});
    }
  }
  return {decisions, examples, missing, alone};
}

// Return only automatic candidates. The article template still pins editorial links first.
export function createReaderRecommender(posts, rerank) {
  if (!rerank) return createRelatedRecommender(posts);
  const pool = readerPool(posts);
  return post => {
    const {decision, ranked} = pool(post);
    const available = slots - decision.locked.length;
    const order = available && decision.actions.length ? rerank(decision) : null;
    if (order == null) return ranked.slice(0, slots).map(item => item.candidate);
    const bySlug = new Map(ranked.map(({candidate}) => [candidate.slug, candidate]));
    const eligible = new Set(decision.actions.map(a => a.id));
    const ordered = [...order, ...decision.actions];
    return ordered.filter(a => eligible.delete(a.id)).slice(0, available).map(a => bySlug.get(a.id));
  };
}
