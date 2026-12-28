// Prepare editable X Web Intents. Only the public Pages index is fetched.
import {readFile} from 'node:fs/promises';
import {site, escape} from './config.mjs';

const paths = {
  article: /^\/blog\/[\w-]+\.html$/,
  publication: /^\/publications\/[\w-]+\/$/,
  math: /^\/math\/\d{4}-\d{2}-\d{2}\/$/,
};

function entries(index, daily) {
  const rows=index.filter(row=>Object.hasOwn(paths,row.kind) && (daily || row.kind!=='math'));
  if (!rows.length || rows.some(row=>!paths[row.kind].test(row.url) || !row.title?.trim() || !row.date))
    throw Error('Invalid publication index');
  return rows.sort((a,b)=>b.date.localeCompare(a.date));
}

// Addresses survive edits. A title and date can also identify a moved page.
const identity = row => JSON.stringify([row.kind,row.date,row.title]);
export function additions(previous, current, daily=false) {
  const old=entries(previous,daily);
  const next=entries(current,daily);
  const urls=new Set(old.map(row=>row.url));
  const titles=new Set(old.map(identity));
  const known=row=>urls.has(row.url)||titles.has(identity(row));
  for (const kind of new Set(next.map(row=>row.kind))) {
    if (!next.some(row=>row.kind===kind && known(row))) throw Error('No matching publication history');
  }
  const latestMath=next.find(row=>row.kind==='math');
  return next.filter(row=>{
    if (row.archiveOnly || known(row) || (row.kind==='math' && row!==latestMath)) return false;
    urls.add(row.url);
    titles.add(identity(row));
    return true;
  });
}

const clean = value => value.replace(/\\[()]/g,'').replace(/https?:\/\/\S+/giu,'')
  .replace(/@/g,'＠').replace(/\s+/gu,' ').trim();
const markdown = text => escape(text).replace(/[\\\x60*_[\]~|]/g,'\\$&');

// Leave space for the attached URL. Non-ASCII characters cost at most two units.
function clip(text, budget) {
  let used=0;
  let result='';
  for (const char of text) {
    used+=char.codePointAt(0)<128?1:2;
    if (used>budget) return result.trimEnd()+'…';
    result+=char;
  }
  return result;
}

export function draft(row) {
  if (!paths[row.kind]?.test(row.url)) throw Error('Unexpected URL');
  const url=site.url+row.url;
  const title=clean(row.title);
  const summary=clean(row.description || '');
  const text=clip(summary && clip(title,204)===title ? title+'\n\n'+summary : title,248);
  const intent='https://x.com/intent/tweet?'+new URLSearchParams({text,url});
  const excerpt=text.split('\n\n')[1];
  return '### ['+markdown(title)+']('+url+')\n\n'
    +(excerpt ? markdown(excerpt)+'\n\n' : '')
    +'[**发布到 X · Review on X**]('+intent+')';
}

export function summary(rows) {
  if (!rows.length) return 'No new publications to share on X. / 本次没有需要分享到 X 的新内容。';
  return [
    '## 分享新内容 · Share on X',
    '链接只打开草稿。请核对登录账号和文案，再在 X 中确认发布。  \nCheck the signed-in account and edit the draft before publishing on X.',
    ...rows.map(draft),
  ].join('\n\n');
}

export async function prepare(current, {daily=false,request=fetch}={}) {
  try {
    const url=new URL('/search-index.json',site.url);
    url.searchParams.set('before',Date.now());
    const response=await request(url,{redirect:'error',signal:AbortSignal.timeout(10000)});
    if (!response.ok) throw Error('Live index unavailable');
    return summary(additions(await response.json(),current,daily));
  } catch {
    return 'Could not compare publication indexes. Use Share on the article page. / 无法核对线上索引，已跳过 X 草稿。可在文章页手动分享。';
  }
}

if (import.meta.main) {
  const index=JSON.parse(await readFile('dist/search-index.json','utf8'));
  const daily=process.env.X_POST_DAILY_MATH==='true';
  if (process.argv[2]==='--preview') {
    const rows=entries(index,daily).filter(row=>!row.archiveOnly);
    console.log(summary([...new Set(rows.map(row=>row.kind))].map(kind=>rows.find(row=>row.kind===kind))));
  } else if (process.argv[2]==='--prepare') {
    console.log(await prepare(index,{daily}));
  } else throw Error('Choose --preview for local examples or --prepare to compare with the live site.');
}
