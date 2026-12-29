import {createHash} from 'node:crypto';

// site.js runs as a classic browser script. The parity test exercises its actual search handler.
function match(record, order, tokens) {
  const fields = [
    [[record.title, record.titleEn], 100, 'title-match'],
    [record.tags || [], 60, 'tag-match'],
    [[record.description, record.descriptionEn], 20, 'description-match'],
    [[record.searchText, record.searchTextEn, record.searchTextZh], 1, 'body-match'],
  ].map(([values, weight, feature]) => ({text: values.join(' ').toLowerCase(), weight, feature}));
  let score = 0;
  const features = new Set();
  for (const token of tokens) {
    const field = fields.find(({text}) => text.includes(token));
    if (!field) return null;
    score += field.weight;
    features.add(field.feature);
  }
  return {record, order, score, features: fields.map(f => f.feature).filter(f => features.has(f))};
}

export function searchDecision(index, query) {
  const tokens = query.trim().toLowerCase().split(/\s+/).filter(Boolean);
  const context = /\p{Script=Han}/u.test(query) ? 'zh' : 'en';
  // Equivalent permutations and repeated terms cannot supply independent votes.
  // Keep the original tokens for scoring so repeated terms retain their weights.
  const hash = createHash('sha256').update([...new Set(tokens)].sort().join(' ')).digest('hex');
  const actions = index.map((record, order) => match(record, order, tokens)).filter(Boolean)
    .sort((a, b) => b.score - a.score || a.order - b.order).slice(0, 10)
    .map(({record, features}) => ({
      id: record.url,
      label: (context === 'zh' ? record.title : record.titleEn) || record.title || record.titleEn || record.url,
      features,
    }));
  return {domain: 'search', id: `search/${hash}`, context, title: '站内搜索', actions};
}
