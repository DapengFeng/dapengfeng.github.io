import {mkdirSync, readFileSync, readdirSync, renameSync, rmSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {digest, observation, rank} from './kernel.mjs';

// Keep a single replaceable observation per source, separate from artifacts
// uploaded by CI. A retry on the same source cannot increase its vote.
export function memory(root) {
  function file(group) {
    if (!/^[a-f0-9]{16}$/.test(group)) throw Error('Invalid observation ID');
    return join(root, group + '.json');
  }
  function read(group) {
    try {
      const rows = JSON.parse(readFileSync(file(group), 'utf8'));
      if (!Array.isArray(rows) || !rows.length || rows.some(r => r.group !== group)) {
        throw Error('Invalid observation ' + group);
      }
      return rows;
    } catch (error) {
      if (error.code === 'ENOENT') return [];
      throw error;
    }
  }
  function list() {
    let names;
    try { names = readdirSync(root); }
    catch (error) {
      if (error.code === 'ENOENT') return [];
      throw error;
    }
    return names.filter(n => /^[a-f0-9]{16}\.json$/.test(n)).sort()
      .flatMap(n => read(n.slice(0, 16)));
  }
  function remember(decision, choices, origin = decision.id) {
    if (!choices.length) throw Error('Missing feedback');
    const rows = [...new Set(choices)].map(choice => observation({decision, choice}, origin));
    const {group} = rows[0];
    mkdirSync(root, {recursive:true, mode:0o700});
    const temp = file(group) + '.' + process.pid + '.tmp';
    writeFileSync(temp, JSON.stringify(rows) + '\n', {mode:0o600});
    renameSync(temp, file(group));
    return group;
  }
  function order(decision, rules, origin = decision.id, retry = new Set()) {
    const baseline = rank(decision, rules);
    const active = retry.size ? baseline.toSorted((a,b) => Number(retry.has(b.id)) - Number(retry.has(a.id))) : baseline;
    const rows = read(digest([decision.domain, origin]));
    const snapshot = decision.actions.map(a => ({id:a.id, features:a.features}));
    if (!rows.length || rows[0].decision.context !== decision.context ||
        digest(rows[0].decision.actions) !== digest(snapshot)) return active;
    const choices = new Set(rows.map(r => r.choice));
    return active.toSorted((a,b) => Number(choices.has(b.id)) - Number(choices.has(a.id)));
  }
  return {list, remember, order, forget:group => rmSync(file(group))};
}
