// Offline only. One anonymous test diary per browser. No site imports this file.
import {readFileSync} from 'node:fs';

export function measure(events) {
  let last=0, expires=0, focused=false, foreground=0, active=0;
  for (const [at,event] of events) {
    if (!Number.isFinite(at) || at<last) throw Error('Expected increasing elapsed seconds');
    if (focused) {
      foreground+=at-last;
      active+=Math.max(0,Math.min(at,expires)-last);
    }
    if (event==='focus') {
      if (!focused) expires=at+60;
      focused=true;
    } else if (event==='activity') {
      if (focused) expires=at+60;
    } else if (event==='blur' || event==='hide' || event==='end') {
      focused=false;
    } else throw Error('Unknown study event');
    last=at;
  }
  if (events.at(-1)?.[1]!=='end') throw Error('End each sample explicitly');
  return {foreground,active};
}

function median(values) {
  const sorted=values.toSorted((a,b)=>a-b);
  const m=Math.floor(sorted.length/2);
  return sorted.length%2 ? sorted[m] : (sorted[m-1]+sorted[m])/2;
}

export function summarize(diaries) {
  const pages=new Map();
  let days=0, returns=0;
  for (const diary of diaries) {
    const dates=new Set();
    for (const {day,page,events} of diary) {
      if (!/^\d{4}-\d{2}-\d{2}$/.test(day) || new Date(day).toISOString().slice(0,10)!==day) throw Error('Expected a calendar date');
      if (!/^\/blog\/[a-zA-Z0-9_-]+\.html$/.test(page)) throw Error('Expected an article path without query or fragment');
      const sample=measure(events);
      if (!sample.foreground) continue;
      dates.add(Date.parse(day)/86400000);
      if (!pages.has(page)) pages.set(page,[]);
      pages.get(page).push(sample);
    }
    const sorted=[...dates].sort((a,b)=>a-b);
    days+=sorted.length;
    for(let i=1;i<sorted.length;i++) if(sorted[i]-sorted[i-1]<=30) returns++;
  }
  return {
    browserDays:days, returningBrowserDays:returns, returningShare:days?returns/days:null,
    pages:[...pages].map(([page,samples])=>({
      page, views:samples.length,
      medianForegroundSeconds:median(samples.map(s=>s.foreground)),
      medianActiveSeconds:median(samples.map(s=>s.active)),
    })),
  };
}

if (import.meta.main) {
  const report=summarize(JSON.parse(readFileSync(0,'utf8')));
  console.log(JSON.stringify(report,null,2));
}
