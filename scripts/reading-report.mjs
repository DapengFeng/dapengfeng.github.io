// Private terminal output only. Importing this module never invokes Wrangler.
import {execFileSync} from 'node:child_process';
import {existsSync} from 'node:fs';
import {dirname} from 'node:path';
import {readingPageId} from './reading-config.mjs';

const config = 'workers/reading/wrangler.jsonc';

export function queryD1(sql) {
  if (process.cwd() !== dirname(import.meta.dirname)) throw new Error('请在仓库根目录运行阅读报表。');
  if (!existsSync(config)) throw new Error(`找不到 ${config}，请先配置本地 Wrangler。`);
  try {
    return JSON.parse(execFileSync('npx', [
      '--no-install', 'wrangler@4.147.0', 'd1', 'execute', 'DB', '--remote',
      '--config', config, '--json', '--command', sql,
    ], {
      encoding: 'utf8', timeout: 60_000, maxBuffer: 4 * 1024 * 1024,
      env: {...process.env, WRANGLER_SEND_METRICS: 'false'},
      stdio: ['ignore', 'pipe', 'pipe'],
    }));
  } catch {
    // Wrangler errors can contain account details.
    throw new Error('D1 查询失败，请检查本地 Wrangler 版本、登录状态、数据库配置和网络。');
  }
}

function reportDays(args, now) {
  const [count = '30'] = args;
  if (args.length > 1 || !['7', '30', '90'].includes(count)) {
    throw new Error('用法  node scripts/reading-report.mjs [7|30|90]');
  }
  const today = new Intl.DateTimeFormat('sv-SE', {timeZone: 'Asia/Shanghai'}).format(now);
  const end = Date.parse(today);
  return Array.from({length: Number(count)}, (_, i) =>
    new Date(end - (count - 1 - i) * 86_400_000).toISOString().slice(0, 10));
}

const percent = (n, total) => total ? `${(100 * n / total).toFixed(1)}%` : '—';

function visitsLine(label, browsers, returns) {
  return `${label}  ${String(browsers).padStart(8)}  ${String(returns).padStart(8)}  ${percent(returns, browsers).padStart(8)}`;
}

function readingLine(title, {views, foreground, active, active30, active120}) {
  const mean = seconds => views ? (seconds / views).toFixed(1) : '—';
  const cells = [views, active, mean(foreground), mean(active), percent(active30, views), percent(active120, views)];
  return cells.map(cell => String(cell).padStart(8)).join('  ') + '  ' + title;
}

export async function readingReport(args, {query, loadPosts, now = new Date()}) {
  const days = reportDays(args, now);
  const range = `day BETWEEN '${days[0]}' AND '${days.at(-1)}'`;
  const result = query(`
    SELECT day, browser_days, returning_days FROM daily_visits WHERE ${range};
    SELECT page, SUM(views) AS views, SUM(foreground) AS foreground, SUM(active) AS active,
           SUM(active30) AS active30, SUM(active120) AS active120
    FROM daily_reading WHERE ${range}
    GROUP BY page ORDER BY active DESC, views DESC, page;`);
  if (!Array.isArray(result) || result.length !== 2 || !result.every(r => r?.success && Array.isArray(r.results))) {
    throw new Error('D1 未返回完整的访问与阅读统计。');
  }
  const visits = new Map(result[0].results.map(row => [row.day, row]));
  const articles = result[1].results;
  const lines = [
    `阅读统计  ${days[0]} 至 ${days.at(-1)}（北京时间，含今日）`,
    '同一浏览器每天计一次，前 30 天内来过即算回访。回访占比按浏览器日计算。',
    '',
    '日期        浏览器日  回访日数  回访占比',
  ];
  let browsers = 0, returns = 0;
  for (const day of days) {
    const {browser_days = 0, returning_days = 0} = visits.get(day) ?? {};
    lines.push(visitsLine(day, browser_days, returning_days));
    browsers += browser_days;
    returns += returning_days;
  }
  lines.push(visitsLine('合计      ', browsers, returns), '', '文章按累计活跃时长排序（单位为秒）。平均时长和活跃达标比例均按浏览次数计算。');
  if (!articles.length) return [...lines, '暂无文章阅读记录。'].join('\n');

  const titles = new Map((await loadPosts()).map(post => [readingPageId(post.url), post.title]));
  const total = {views: 0, foreground: 0, active: 0, active30: 0, active120: 0};
  lines.push('浏览次数  活跃合计  平均前台  平均活跃     ≥30秒    ≥120秒  文章');
  for (const row of articles) {
    lines.push(readingLine(titles.get(row.page) ?? `未匹配文章（${row.page}）`, row));
    for (const key of Object.keys(total)) total[key] += row[key];
  }
  lines.push(readingLine('合计', total));
  return lines.join('\n');
}

if (import.meta.main) {
  try {
    const loadPosts = async () => (await import('./content.mjs')).loadContent();
    console.log(await readingReport(process.argv.slice(2), {query: queryD1, loadPosts}));
  } catch (error) {
    console.error(error.message);
    process.exitCode = 1;
  }
}
