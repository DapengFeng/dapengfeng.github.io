import test from 'node:test';
import assert from 'node:assert/strict';
import {measure,summarize} from '../scripts/reading-study.mjs';

test('local reading study excludes hidden intervals and caps inactivity at 60 seconds',()=>{
  const events=[[0,'focus'],[10,'activity'],[90,'hide'],[100,'blur'],[110,'activity'],[150,'focus'],[155,'end']];
  assert.deepEqual(measure(events),{foreground:95,active:75});
  assert.throws(()=>measure([[15,'focus'],[10,'end']]));
  assert.throws(()=>measure([[0,'focus']]));
});

test('a returning browser-day requires a prior distinct day within the last 30 days',()=>{
  const view=(day,t=5)=>({day,page:'/blog/a.html',events:[[0,'focus'],[t,'end']]});
  const summary=summarize([
    [view('2026-01-31',15),view('2026-01-01'),view('2026-01-01',20),view('2026-03-03',40)],
    [view('2026-01-31',0),view('2026-02-01',80)],
  ]);
  assert.deepEqual(summary,{
    browserDays:4,returningBrowserDays:1,returningShare:0.25,
    pages:[{page:'/blog/a.html',views:5,medianForegroundSeconds:20,medianActiveSeconds:20}],
  });
  assert.equal(summarize([]).returningShare,null);
  assert.throws(()=>summarize([[{...view('2026-01-31'),page:'/blog/a.html?q=private'}]]));
});
