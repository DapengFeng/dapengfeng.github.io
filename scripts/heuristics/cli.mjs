import {execFileSync} from 'node:child_process';
import {existsSync, readFileSync, renameSync, writeFileSync} from 'node:fs';
import {createInterface} from 'node:readline';
import {loadContent} from '../content.mjs';
import {runSuites, discoverSuites} from '../check-browsers.mjs';
import {categories} from '../config.mjs';
import {editorial} from '../editorial-views.mjs';
import {memory} from './memory.mjs';
import {digest, observation, promote, rank, replay, scopeOf} from './kernel.mjs';
import {feedback, writingVersion} from './feedback.mjs';
import {policy, policyFile, orderForReader, readingOrder, readingOrderFile} from './policy.mjs';
import {readingCommand, readingHints} from './reading-workflow.mjs';
import {changedPaths, projectDecision, projectExamples} from './project.mjs';
import {writingBrief, writingDecisions} from './writing.mjs';
import {definitions, principles, forManuscript, stateOf, writingRules} from './principles.mjs';
import {draftingView, semantic, semanticReplay} from './semantic.mjs';
import {readManuscript, reviewPassages} from './manuscript.mjs';
import {reviewCases} from './review-cases.mjs';
import {readerDecisions} from './reader.mjs';
import {searchDecision} from './search.mjs';

const local = memory('.heuristics');
const author = principles('.heuristics');
const currentRules = () => writingRules(author.list());
const journal = feedback('.heuristics');
const summaries = semantic('.heuristics');
const help = `npm run hs -- plan [files...]           根据工作区或指定文件排定检查
             check [files...]          在现有构建上执行计划中的浏览器套件
             writing <slug|category>   查看写作原则，新稿可加 --series <id> 和 --tag <tag>
             review <slug>             对照中英文稿件检查写作原则
             cases [category]          查看审稿中反复遇到的问题和原文实例
             principles                查看文体默认原则、本机偏好及适用范围
             learn                     从标准输入接收 Agent 提炼的原则数组
             unlearn <scope> <key>     移除指定范围的一条写作原则
             feedback <slug> <key> <failure|reward>  记录作者对本稿某条原则的反馈
             history                   查看测试、写作和排序的本机反馈
             erase <id>                移除该对象的运行记录
             compress                  合并重复定义并压缩反馈历史
             semantic                  回放简写，列出可供对照的原则
             semantic preview          从标准输入预览共用写法和局部差异
             semantic apply <token>    用同一输入启用预览过的简写
             semantic undo <id>        撤销指定的简写组
             reader <slug>             查看人工推荐与自动候选
             reading                   本机查看文章复核与推荐预览
             reading sync [7|30|90]    从 D1 获取两期已结算的文章日汇总
             reading import | clear    从标准输入导入汇总，或清除本机快照
             reading article <slug>    核对这篇文章的两期阅读表现
             reading compare <slug> <上线日>  排除上线当天，对比前后完整周
             reading apply <编号>      采用一项已核对的推荐调整
             reading reset <slug>      撤回该来源文章的阅读调整
             search                    从标准输入读取一行，在本地索引中搜索
             replay                    对照原始顺序和候选规则
             accept <proposal-id>      将一条通过验收的规则写入仓库策略文件
             reset <domain/context>    将指定范围恢复为原始排序
             memory | forget <id>      查看或移除本机反馈
在 plan、writing、reader 或 search 的末尾加 --prefer <动作标识> 可记录偏好。`;

function show(decision, preferred, origin = decision?.id, limit = Infinity) {
  if (!decision) throw Error('未找到文章或没有可调整的推荐位。');
  if (preferred) {
    const key = local.remember(decision, [preferred], origin);
    journal.preference(decision, origin, preferred);
    console.log('已记录本机反馈', key);
  }
  const source = digest([decision.domain,origin]);
  const pending = decision.scope ? journal.list().filter(r => r.kind === 'check' && r.source === source &&
    r.last !== 'reward' && decision.actions.some(a => a.id === r.action)) : [];
  const retry = new Set(pending.filter(r => r.last === 'failure').map(r => r.action));
  const base = rank(decision, policy.rules);
  const standard = decision.domain === 'reader' ? orderForReader(decision) : base;
  const ordered = local.order(decision, policy.rules, origin, retry, standard);
  const personal = ordered.some((a,i) => a.id !== standard[i].id);
  const rule = policy.rules.find(r => r.scope === scopeOf(decision));
  console.log('\n' + decision.title, '[' + scopeOf(decision) + ']', rule ? rule.feature + ' +' + rule.lift : '默认策略');
  if (standard.some((a,i) => a.id !== base[i].id)) console.log('已使用审阅过的阅读排序。');
  if (personal) console.log('本机反馈已调整顺序，仅用于当前决策。');
  if (decision.locked?.length) console.log('保留人工推荐', decision.locked.join(', '));
  if (decision.scope) {
    console.log('浏览器检查', decision.scope, ordered.length + ' 项，顺序不改变覆盖范围');
    if (pending.length) console.log('本轮待复核', pending.map(r => r.action).join(', '));
    if (retry.size) console.log('保留明确偏好，本轮优先复查失败项，超时不参与排序。');
  }
  const n = Math.min(limit, ordered.length);
  for (const [i, a] of ordered.slice(0, n).entries()) {
    const note = decision.actions.indexOf(a) === i ? '' : '（原第 ' + (decision.actions.indexOf(a)+1) + ' 位）';
    console.log(' ', i+1, a.id, a.label + note);
  }
  if (ordered.length > n) console.log('  另有 ' + (ordered.length-n) + ' 项');
  return ordered;
}

async function writing(post, preferred, {review = false, limit} = {}) {
  const applicable = forManuscript(currentRules(), post);
  const decision = post.slug ? writingDecisions([post])[0] : writingBrief(post.category);
  show(decision, preferred, decision.id, limit);
  if (applicable.length) {
    console.log(review ? '逐条核对正文，标出依据或修改位置' : '本稿写作原则');
    const records = journal.list().filter(r => r.kind === 'writing');
    const {text,owners} = draftingView(applicable,review ? [] : summaries.list(),records);
    const source = post.slug && digest(['post',post.slug]);
    const outcomes = applicable.map(rule => {
      const version = writingVersion(rule);
      const examples = records.filter(r => r.version === version);
      const failed = examples.filter(r => r.last === 'failure');
      const unresolved = failed.some(r => r.source === source);
      return {rule, unresolved, failures:failed.length, rewards:examples.length-failed.length};
    });
    outcomes.sort((a,b) => Number(b.unresolved)-Number(a.unresolved));
    const lines = Map.groupBy(outcomes,({rule}) => text.get(rule) === '' ? owners.get(rule) : rule);
    for (const [rule,line] of lines) {
      console.log(' ',line.map(o => label(o.rule)).join(' '),review ? rule.check : text.get(rule));
      for (const {rule:r,unresolved,failures,rewards} of line) {
        if (failures || rewards) console.log('   ',line.length > 1 ? label(r) : '',unresolved ? '本篇有未解决反馈。' : '',
          '同一版原则获认可 ' + rewards + ' 篇，待复核 ' + failures + ' 篇。');
      }
    }
  }
  if (limit === undefined) {
    if (post.slug && !post.draft) for (const line of await readingHints(post.slug)) console.log(line);
    console.log('同类稿件复核（按需选用，实例见 npm run hs -- cases ' + post.category + '）');
    for (const item of reviewCases(post.category)) console.log(' ', item.question);
  }
  if (review) {
    const excerpts = reviewPassages(post);
    console.log('抽查双语首尾，全文仍需逐段复核');
    console.log(excerpts.join('\n') || '未提取到段落，请直接查看稿件。');
  }
}

async function readJSON() {
  if (process.stdin.isTTY) throw Error('请通过标准输入传递提炼后的 JSON。');
  let input = '';
  for await (const chunk of process.stdin.setEncoding('utf8')) {
    input += chunk;
    if (input.length > 32768) throw Error('请仅传递精简的写作原则。');
  }
  try { return JSON.parse(input); } catch { throw Error('预期写作原则 JSON。'); }
}

async function learn() {
  const items = await readJSON();
  const rows = author.learn(items,readManuscript);
  summaries.prune(writingRules(rows));
  for (const row of rows) {
    if (items.some(item => item.scope === row.scope && item.key === row.key)) {
      console.log(row.scope, row.key, stateOf(row));
    }
  }
}

const label = r => '[' + r.scope + ' · ' + r.key + ']';

async function reportSummaries(candidates) {
  const groups = summaries.list();
  if (!candidates && !groups.length) return;
  const result = semanticReplay(currentRules(),await loadContent(),journal.list(),groups);
  console.log('已回放',result.total,'篇，简写覆盖',result.affected,'篇。写作提示正文合计',
    result.after,'字，节省',result.before-result.after,'字。');
  for (const [id,hit] of result.hits) {
    console.log(' ',id,hit.articles,'篇，组内原文',hit.before,'字，简写',hit.after,'字。');
    if (candidates) for (const [i,{row,text}] of result.labels.get(id).entries()) {
      console.log('   ',i === 0 ? '共用' : '差异',row ? label(row) : '原定义已变',text || '共用写法已覆盖');
    }
  }
  if (candidates && result.pairs.length) {
    console.log('下列原则在同一稿件中生效，需逐对核对写法和反例。');
    for (const pair of result.pairs) {
      console.log(' ',label(pair.left),label(pair.right),pair.count,'篇',pair.extend ? '可对照已有组 ' + pair.extend : '');
    }
  }
}

async function semanticCommand(args) {
  if (!args.length) return reportSummaries(true);
  const [action,id] = args;
  if (action === 'undo' && args.length === 2) {
    summaries.undo(id);
    return console.log('已撤销简写组',id);
  }
  if (!(action === 'preview' && args.length === 1 || action === 'apply' && args.length === 2)) throw Error(help);
  const spec = await readJSON();
  const input = [spec,currentRules(),await loadContent(),journal.list()];
  if (action === 'apply') return console.log('已启用本机简写组',summaries.apply(id,...input));
  const {core,group,examples,token} = summaries.preview(...input);
  const compare = (r,s) => console.log(label(r),r.rule,'\n  简写',s,'\n  原检查',r.check);
  compare(core,group.core.text);
  for (const e of examples) {
    compare(e.row,e.text || '共用写法已完整覆盖，起草时合并显示。');
    console.log('  与共用写法合计从',e.before,'字减至',e.after,'字。覆盖',e.slugs.length,'篇，例',e.slugs[0]);
  }
  console.log('逐项核对通过后，用相同输入执行 npm run hs -- semantic apply',token);
}

function scores(report) {
  if (!report.rule) return '';
  const pair = (a,b) => a.mrr.toFixed(3) + ' / ' + b.mrr.toFixed(3);
  return [report.rule.feature + ' +' + report.rule.lift,
    '拟合 ' + pair(report.baseline, report.fit),
    '留出 ' + pair(report.before, report.after) + '（' + report.after.sources + ' 来源，' + report.after.regressions + ' 项退化）'].join(' · ');
}

async function audit(id) {
  const posts = await loadContent();
  const {examples, decisions:pool, missing, alone} = readerDecisions(posts);
  // Changes in reviewed reading moves invalidate pending reader previews.
  const decisions = pool.map(d => {
    const move = readingOrder.moves.find(m => 'reader/' + m.source === d.id);
    return move ? {...d,readingMove:move} : d;
  });
  const evidence = [...examples.map(e => observation(e)), ...local.list()];
  if (id) {
    save(promote(policy, evidence, id, decisions));
    return;
  }
  console.log('人工推荐 ' + editorial.related.length + ' 条，可回放 ' + examples.length +
    ' 条，源文章 ' + new Set(examples.map(e => e.decision.id)).size + ' 篇。本机排序偏好 ' + (evidence.length-examples.length) + ' 条。');
  console.log('未进入自动推荐前十 ' + missing + ' 条，缺少其他候选 ' + alone + ' 条。');
  console.log('分数为按来源平均的倒数排名，依次为当前策略 / 候选策略。');
  for (const row of replay(policy, evidence, decisions)) {
    console.log('\n' + row.scope, row.sources + ' 来源', row.reason, row.eligible ? row.id : '');
    if (row.audit) {
      console.log('  已启用规则在全部证据中有 ' + row.audit.regressions + ' 项低于原始排名。');
      if (row.audit.regressions) console.log('  请复核。恢复原排序可运行 npm run hs -- reset ' + row.scope);
    }
    if (row.rule) console.log(' ', scores(row));
    if (row.eligible && row.scope.startsWith('reader/')) {
      for (const d of decisions.filter(d => scopeOf(d) === row.scope)) {
        const shown = rules => orderForReader(d,{rules}).slice(0,3-d.locked.length).map(a=>a.id).join(', ');
        const before = shown(policy.rules), after = shown([row.rule]);
        if (before !== after) console.log(' ', d.id, '原', before, '候选', after);
      }
    }
  }
}

function save(next, file = policyFile) {
  const temp = new URL(file.href + '.' + process.pid + '.tmp');
  writeFileSync(temp, JSON.stringify(next,null,2) + '\n', {flag:'wx'});
  renameSync(temp, file);
  if (file === policyFile) console.log('已写入 scripts/heuristics/policy.json。检查差异并重新构建。未提交或发布。');
}

async function main([command = 'plan', ...args]) {
  let preferred;
  const option = args.indexOf('--prefer');
  if (option >= 0) {
    if (!['plan','writing','reader','search'].includes(command) || option !== args.length-2 || !args.at(-1)) throw Error(help);
    preferred = args[option+1];
    args.splice(option);
  }
  if (command === 'help' || command === '--help') return console.log(help);
  if (command === 'reading') {
    for (const line of await readingCommand(args,{saveOrder:next => save(next,readingOrderFile)})) console.log(line);
    return;
  }
  if (command === 'cases' && args.length <= 1) {
    for (const {categories,question,examples} of reviewCases(args[0])) {
      console.log(categories.join(' / '), question);
      for (const [ref,note] of examples) console.log(' ', ref, note);
    }
    return;
  }
  if (command === 'plan' || command === 'check') {
    const files = args.length ? args : changedPaths();
    if (!files.length) console.log('工作区没有变更，沿用 CI 的全量检查范围。');
    const decision = projectDecision(files);
    const head = execFileSync('git',['rev-parse','HEAD'],{encoding:'utf8'}).trim();
    const origin = [head, decision.context];
    const ordered = show(decision, preferred, origin, command === 'plan' && !args.length ? 5 : Infinity);
    if (command === 'plan') {
      if (!args.length) for (const line of await readingHints()) console.log(line);
      for (const file of files) {
        const match = /^content\/posts\/([a-z0-9][a-z0-9_-]*)\.html$/.exec(file);
        if (match && existsSync(file)) await writing(readManuscript(match[1]), null, {limit:2});
      }
      return;
    }
    if (!ordered.length) return;
    if (!existsSync('dist/index.html')) throw Error('请先执行 npm run build。');
    const {scripts} = JSON.parse(readFileSync('package.json','utf8'));
    const suites = discoverSuites(scripts);
    const results = await runSuites(ordered.map(a => suites.find(s => s.name === a.id)),
      {directory:'test-results/heuristic-check'});
    journal.checks(decision,origin,results);
    const failures = projectExamples(decision, results);
    if (failures.length) {
      console.log('待核实的失败或超时', failures.map(e => e.choice).join(', '));
      console.log('确认与本次改动有关后，可在相同的 plan 命令后加 --prefer <检查名> 记录。');
    }
    if (results.some(r => r.status !== 'passed')) process.exitCode = 1;
    return;
  }
  if (command === 'replay' && !args.length) return audit();
  if (command === 'learn' && !args.length) return learn();
  if (command === 'semantic') return semanticCommand(args);
  if (command === 'feedback' && args.length === 3) {
    const [slug,key,outcome] = args;
    const post = readManuscript(slug);
    const rule = forManuscript(currentRules(),post).find(r => r.key === key);
    if (!rule) throw Error('本稿没有启用这条原则。');
    const id = journal.writing(post,rule,outcome);
    console.log('已记录本机写作反馈',id);
    return;
  }
  if (command === 'history' && !args.length) {
    const rows = journal.list();
    if (!rows.length) console.log('本机暂无运行记录。');
    for (const r of rows) console.log(r.id, r.kind, r.scope, r.action, '最近',r.last,
      '· 失败',r.failures,'· 正反馈',r.rewards,'· 超时',r.timeouts);
    return;
  }
  if (command === 'compress' && !args.length) {
    const {bindings,definitions:count} = author.compact();
    const {before,after} = journal.compact();
    console.log('运行记录 ' + before + ' 条，合并后 ' + after + ' 条。');
    console.log('写作原则共 ' + bindings + ' 条范围记录，保留 ' + count + ' 个独立定义。');
    summaries.prune(currentRules());
    return reportSummaries(false);
  }
  if (command === 'unlearn' && args.length === 2) {
    author.forget(...args);
    summaries.prune(currentRules());
    return console.log('已移除本机写作原则。');
  }
  if (command === 'principles' && !args.length) {
    const rows = currentRules();
    for (const group of definitions(rows)) {
      const [row] = group;
      console.log(group.map(r => r.scope + ' ' + stateOf(r)).join('、'),row.key,row.rule || '');
      if (row.check) console.log(' ', row.check);
    }
    return;
  }
  if (command === 'writing' && categories.some(c => c.id === args[0])) {
    const post = {category:args.shift(),tags:[]};
    while (args.length) {
      const [option,value] = args.splice(0,2);
      if (!value?.trim() || value.startsWith('--')) throw Error(help);
      if (option === '--series' && !post.series) post.series = {id:value};
      else if (option === '--tag') post.tags.push(value);
      else throw Error(help);
    }
    return writing(post,preferred);
  }
  if (command === 'search' && !args.length) {
    const index = JSON.parse(readFileSync('dist/search-index.json','utf8'));
    if (process.stdin.isTTY) process.stdout.write('搜索词 > ');
    for await (const line of createInterface({input:process.stdin, terminal:false})) {
      if (!line.trim()) break;
      return show(searchDecision(index,line), preferred);
    }
    throw Error('请输入非空搜索词。');
  }
  if (command === 'memory' && !args.length) {
    const rows = local.list();
    if (!rows.length) console.log('本机还没有排序偏好。用 history 查看运行记录。');
    for (const row of rows) console.log(row.group, scopeOf(row.decision), row.choice);
    return;
  }
  if (args.length !== 1 || !args[0].trim()) throw Error(help);
  const [value] = args;
  switch (command) {
    case 'accept': return audit(value);
    case 'reset': {
      if (!policy.rules.some(r => r.scope === value)) throw Error('该范围没有已启用的规则。');
      return save({...policy, rules:policy.rules.filter(r => r.scope !== value)});
    }
    case 'erase': return journal.forget(value);
    case 'forget': {
      const record = journal.list().find(r => r.kind === 'preference' && r.source === value);
      local.forget(value);
      if (record) journal.forget(record.id);
      return;
    }
    case 'writing': return writing(readManuscript(value),preferred);
    case 'review': return writing(readManuscript(value),null,{review:true});
    case 'reader': {
      const data = readerDecisions(await loadContent());
      return show(data.decisions.find(d => d.id === 'reader/' + value), preferred);
    }
    default: throw Error(help);
  }
}

main(process.argv.slice(2)).catch(error => {
  console.error(error.message);
  process.exitCode = 1;
});
