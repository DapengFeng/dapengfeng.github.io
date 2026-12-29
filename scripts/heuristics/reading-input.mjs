import {randomUUID} from 'node:crypto';
import {mkdirSync, readFileSync, renameSync, rmSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {queryD1} from '../reading-report.mjs';

const dayMs = 86_400_000;
const counters = ['views','foreground','active','active30','active120'];
const rowKeys = ['day','page',...counters];
const invalid = () => { throw Error('阅读汇总格式或数据不符合要求。'); };
const iso = time => new Date(time).toISOString().slice(0,10);
const validDay = day => typeof day === 'string' && /^\d{4}-\d\d-\d\d$/.test(day) &&
  Number.isFinite(Date.parse(day)) && iso(Date.parse(day)) === day;

// The Worker still accepts snapshots from yesterday until 00:15 Beijing time.
export function closedReadingDay(now = new Date()) {
  return iso(now.getTime() + 8 * 3_600_000 - 15 * 60_000 - dayMs);
}

function startDay(days, end) {
  if (![7,30,90].includes(days)) throw Error('阅读对比窗口须为 7、30 或 90 天。');
  return iso(Date.parse(end) - (2 * days - 1) * dayMs);
}

function fields(value, keys) {
  if (!value || typeof value !== 'object' || Array.isArray(value) ||
      Object.keys(value).length !== keys.length || !keys.every(key => Object.hasOwn(value,key))) invalid();
}

export function validateReadingWindow(value, now = new Date()) {
  fields(value,['days','end','rows']);
  const {days,end,rows} = value;
  if (!validDay(end) || end > closedReadingDay(now)) throw Error('阅读汇总的截止日必须是已封账的北京时间日期。');
  if (!Array.isArray(rows) || rows.length > 20_000) invalid();
  const start = startDay(days,end);
  const seen = new Set();
  const clean = [];
  let total = 0;
  for (const row of rows) {
    fields(row,rowKeys);
    const {day,page,views,foreground,active,active30,active120} = row;
    if (!validDay(day) || day < start || day > end || typeof page !== 'string' || !/^[a-f0-9]{12}$/.test(page) ||
        seen.has(day + page) || counters.some(k => !Number.isSafeInteger(row[k]) || row[k] < 0)) invalid();
    seen.add(day + page);
    total += views;
    if (views < 1 || total > Number.MAX_SAFE_INTEGER / 86400 ||
        active120 > active30 || active30 > views || foreground > 86400 * views || active > foreground) invalid();
    // A view contributes 0–29, 30–119 or 120–86400 active seconds.
    // Even a zero-active view needs at least one foreground second.
    const short = views - active30, medium = active30 - active120;
    const min = 30 * medium + 120 * active120;
    if (active < min || active > 29 * short + 119 * medium + 86400 * active120 ||
        foreground < min + short) invalid();
    clean.push({day,page,views,foreground,active,active30,active120});
  }
  clean.sort((a,b) => a.day.localeCompare(b.day) || a.page.localeCompare(b.page));
  return {days,end,rows:clean};
}

export function readReadingWindow({days = 30, now = new Date(), query = queryD1} = {}) {
  const end = closedReadingDay(now);
  const start = startDay(days,end);
  const result = query(`SELECT day, page, views, foreground, active, active30, active120
    FROM daily_reading WHERE day BETWEEN '${start}' AND '${end}';`);
  if (!Array.isArray(result) || result.length !== 1 || result[0]?.success !== true || !Array.isArray(result[0].results)) {
    throw Error('D1 未返回完整的文章阅读汇总。');
  }
  return validateReadingWindow({days,end,rows:result[0].results},now);
}

// Replace the snapshot as a whole. Retrying a sync never adds to old counts.
export function readingStore(directory = '.heuristics') {
  const path = join(directory,'reading.json');
  function load(now) {
    try { return validateReadingWindow(JSON.parse(readFileSync(path,'utf8')),now); }
    catch (error) {
      if (error.code === 'ENOENT') return null;
      throw Error('无法读取本地阅读汇总，请清除或重新导入。');
    }
  }
  function save(value,now) {
    const snapshot = validateReadingWindow(value,now);
    mkdirSync(directory,{recursive:true,mode:0o700});
    const temp = path + '.' + randomUUID() + '.tmp';
    try {
      writeFileSync(temp,JSON.stringify(snapshot) + '\n',{flag:'wx',mode:0o600});
      renameSync(temp,path);
    } finally {
      rmSync(temp,{force:true});
    }
    return snapshot;
  }
  return {save,load,clear:() => rmSync(path,{force:true})};
}
