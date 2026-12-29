import test from 'node:test';
import assert from 'node:assert/strict';
import {curatedRelated, editorial} from '../scripts/editorial-views.mjs';
import {readerDecisions} from '../scripts/heuristics/reader.mjs';
import {orderForReader, siteRecommender, validateReadingOrder} from '../scripts/heuristics/policy.mjs';
import {readingProposals} from '../scripts/heuristics/reading-rank.mjs';

const post = (slug, fields = {}) => ({slug, title:'内存', category:'systems', tags:['cache'], minutes:5, ...fields});
const posts = [post('source'),post('a'),post('b'),post('c'),post('d')];
const none = {version:1, rules:[]};
const order = (...moves) => ({version:1, moves});
const move = {source:'source', promote:'b', over:'a'};
const weak = {views:100, dates:5, peakViews:25, active30:20, active120:10};
const strong = {...weak, active30:80, active120:40};
const signal = (current, previous = current) => ({current,previous});
const signals = (a = signal(weak), b = signal(strong)) => new Map([['a', a], ['b', b]]);
const proposals = (data, pages = posts, active = none) =>
  readingProposals(pages, data, active).filter(m => m.source === 'source');
const visible = (pages, applied, active = none) => {
  const recommend = siteRecommender(pages, active, applied);
  return curatedRelated(pages[0], pages, recommend(pages[0])).map(p => p.slug);
};

test('repeatable reading advantages change one public slot only after review', () => {
  const moves = readingProposals(posts, signals(), none);
  assert.deepEqual(moves.map(m => m.source), ['c','d','source']);
  assert.deepEqual(moves, readingProposals(posts.toReversed(), signals(), none));
  assert.deepEqual(proposals(signals()), [move]);
  const approved = validateReadingOrder(order(...moves));
  assert.deepEqual(visible(posts, order()), ['a','b','c']);
  assert.deepEqual(visible(posts, approved), ['b','a','c']);
  const decision = readerDecisions(posts).decisions[0];
  assert.deepEqual(orderForReader(decision, none, approved).map(a => a.id), ['b','a','c','d']);
  assert.deepEqual(decision.actions.map(a => a.id), ['a','b','c','d']);
  for (const item of approved.moves) assert.deepEqual(Object.keys(item).sort(), ['over','promote','source']);
});

test('both windows require broad samples, distinct 30s rates and no loss of 120s reads per view', () => {
  const problems = [
    null, {...strong, dates:2}, {...strong, peakViews:51},
    {...strong, views:19, active30:19, active120:10, peakViews:5},
    {...strong, active30:29, active120:10},
    {...strong, active120:9},
    {...strong, views:10000, active30:2000, active120:1000, peakViews:2500},
  ];
  assert.deepEqual(proposals(new Map()), []);
  for (const bad of problems) {
    assert.deepEqual(proposals(signals(signal(weak), signal(bad,strong))), []);
    assert.deepEqual(proposals(signals(signal(weak), signal(strong,bad))), []);
  }
  assert.deepEqual(proposals(signals(signal({...weak, dates:1}))), []);
});

test('an unsuccessful holdout cannot be used to find a second pair', () => {
  const data = signals(signal(weak), signal(weak,strong));
  data.set('c', signal(weak));
  data.set('d', signal(strong));
  assert.deepEqual(proposals(data), []);
  data.delete('b');
  const swaps = proposals(data);
  assert.deepEqual(swaps, [{source:'source',promote:'d',over:'c'}]);
  assert.deepEqual(visible(posts, order(...swaps)), ['a','b','d']);
});

test('pins take priority and prevent moves outside the remaining visible slots', t => {
  const start = editorial.related.length;
  t.after(() => editorial.related.splice(start));
  const pages = [...posts,post('pin'),post('next')];
  editorial.related.push({source:'source',target:'pin'});
  assert.deepEqual(visible(pages, order(move)), ['pin','b','a']);
  const hidden = {source:'source',promote:'d',over:'c'};
  assert.deepEqual(visible(pages, order(hidden)), ['pin','a','b']);
  editorial.related.push({source:'source',target:'a'});
  assert.deepEqual(proposals(signals(), pages), []);
  assert.deepEqual(visible(pages, order(move)), ['pin','a','b']);
  editorial.related.push({source:'source',target:'next'});
  assert.deepEqual(visible(pages, order(move)), ['pin','a','next']);
});

test('stale plans cannot displace a stronger match, unrelated topic, different length or adjacent part', () => {
  const part = part => ({series:{id:'memory',part}});
  const sets = [
    [posts[0],post('a'),post('b',{category:'math'})],
    [posts[0],post('a'),post('b',{minutesEn:8})],
    [posts[0],post('a',{minutesZh:1}),post('b',{minutesZh:1})],
    [posts[0],post('a'),post('b',{title:'磁盘'})],
    [post('source',part(4)),post('a',part(3)),post('b',part(6))],
    [post('source',part(4)),post('a',part(2)),post('b')],
    [posts[0],post('a'),post('aa'),post('b')],
    [posts[0],post('a'),post('b',{archiveOnly:true})],
    [posts[0],post('a'),post('b',{draft:true})],
  ];
  for (const pages of sets) {
    assert.deepEqual(proposals(signals(),pages), []);
    assert.deepEqual(visible(pages,order(move)),visible(pages,order()));
  }
});

test('review and build evaluate the same neighbors after the shared reader policy', () => {
  const pages = [4,2,6,7,8].map((part,i) => post(posts[i].slug,{series:{id:'course',part}}));
  const active = {version:1, rules:[{scope:'reader/systems',feature:'later-part',lift:2}]};
  assert.deepEqual(visible(pages,order()), ['a','b','c']);
  assert.deepEqual(visible(pages,order(move),active), ['b','c','a']);
  const data = new Map([['b',signal(weak)], ['c',signal(strong)]]);
  const swaps = proposals(data,pages,active);
  assert.deepEqual(swaps,[{source:'source',promote:'c',over:'b'}]);
  assert.deepEqual(visible(pages,order(...swaps),active),['c','b','a']);
});

test('only public slugs, one move per source and the current reading order schema are accepted', () => {
  for (const value of [null, {...order(),version:2}, {...order(),views:5}, order(move,move),
    order(null), order({...move,active:300}), order({...move,source:'a'}),
    order({...move,promote:'a'}), order({...move,over:'/blog/a.html'}),order({...move,source:45})]) {
    assert.throws(() => validateReadingOrder(value), /Invalid/);
  }
});
