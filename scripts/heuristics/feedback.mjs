import {localStore} from './local-store.mjs';
import {digest, scopeOf} from './kernel.mjs';

// Moving a principle between scopes should not detach its counterexamples.
export const writingVersion = row => digest([row.key, row.rule, row.check]);
const status = new Map([['passed','reward'], ['failed','failure'], ['timeout','timeout']]);
const counters = ['failures','rewards','timeouts'];
const fields = ['action','failures','id','kind','last','rewards','scope','source','timeouts','version'];
const validHash = value => typeof value === 'string' && /^[0-9a-f]{16}$/.test(value);
const invalid = () => { throw Error('Invalid heuristic feedback'); };

function identity({kind, source, version}) {
  // A new preference replaces the previous choice for the same source.
  return digest([kind,source,kind === 'preference' ? null : version]);
}

function validate(row) {
  if (!row || !validHash(row.source) || !validHash(row.version) || row.id !== identity(row) ||
      typeof row.scope !== 'string' || typeof row.action !== 'string' ||
      !/^[a-z][a-z0-9_-]{0,63}$/.test(row.action) ||
      !['reward','failure','timeout'].includes(row.last) || row[row.last + 's'] < 1 ||
      counters.some(k => !Number.isSafeInteger(row[k]) || row[k] < 0) ||
      Object.keys(row).sort().join() !== fields.join()) invalid();
  if (row.kind === 'writing') {
    if (row.timeouts || !/^([a-z][a-z0-9-]*|post\/[0-9a-f]{16}|series\/[a-z0-9_-]+|tag\/[a-z0-9\p{Script=Han}._+#-]+)$/u.test(row.scope)) invalid();
  } else if (row.kind === 'check') {
    if (!/^project\/[a-z0-9-]+$/.test(row.scope) || row.version !== digest([row.scope,row.action])) invalid();
  } else if (row.kind !== 'preference' || row.action !== 'preferred' || row.last !== 'reward' ||
      !/^(project|reader|writing|search)\/[a-z0-9-]+$/.test(row.scope)) invalid();
}

function event(kind, scope, action, source, version, last) {
  const row = {kind,scope,action,source,version,last,failures:0,rewards:0,timeouts:0};
  row.id = identity(row);
  if (!['reward','failure','timeout'].includes(last)) invalid();
  row[last + 's']++;
  validate(row);
  return row;
}

// A compact record is itself a valid event, so future updates have exactly
// the same effect as replaying all transitions from the original journal.
function fold(events) {
  const byId = new Map();
  for (const event of events) {
    const row = {...event};
    const previous = byId.get(row.id);
    if (previous && row.kind !== 'preference') {
      for (const key of counters) row[key] += previous[key];
    }
    byId.set(row.id,row);
  }
  return [...byId.values()];
}

function compactEvents(events) {
  const before = events.length;
  const rows = fold(events);
  if (digest(fold(rows)) !== digest(rows)) throw Error('Feedback replay mismatch');
  events.length = 0;
  for (const row of rows) events.push(row);
  return {before,after:rows.length};
}

export function feedback(root) {
  const {read,edit} = localStore(root,'feedback',events => ({version:1,events}),data => {
    if (data?.version !== 1 || !Array.isArray(data.events)) invalid();
    data.events.forEach(validate);
    return data.events;
  });

  function record(batch) {
    if (!batch.length) return [];
    return edit(events => {
      const latest = new Map(events.map(row => [row.id,row]));
      for (const row of batch) {
        const prev = latest.get(row.id);
        if (prev?.last === row.last && prev.version === row.version) continue;
        events.push(row);
        latest.set(row.id,row);
      }
      // Bound the redundant tail even on long-lived workspaces.
      if (events.length - latest.size >= 32) compactEvents(events);
      return [...new Set(batch.map(row => row.id))];
    });
  }
  function checks(decision,origin,results) {
    const scope = scopeOf(decision);
    const source = digest([decision.domain,origin]);
    const planned = new Set(decision.actions.map(a => a.id));
    const batch = [];
    for (const result of results) {
      const last = status.get(result?.status);
      if (last && planned.has(result.name)) batch.push(event('check',scope,result.name,source,digest([scope,result.name]),last));
    }
    return record(batch);
  }
  function writing(post,row,outcome) {
    if (!post?.slug || !row?.rule || !row.check || !['failure','reward'].includes(outcome)) invalid();
    const source = digest(['post',post.slug]);
    const scope = row.scope === 'post/' + post.slug ? 'post/' + source : row.scope;
    return record([event('writing',scope,row.key,source,writingVersion(row),outcome)])[0];
  }
  function preference(decision,origin,choice) {
    if (!decision.actions.some(a => a.id === choice)) invalid();
    const source = digest([decision.domain,origin ?? decision.id]);
    return record([event('preference',scopeOf(decision),'preferred',source,digest(choice),'reward')])[0];
  }
  function forget(id) {
    edit(events => {
      if (!events.some(row => row.id === id)) throw Error('Unknown feedback ID');
      for (let i = events.length - 1; i >= 0; i--) if (events[i].id === id) events.splice(i,1);
    });
  }
  return {checks,writing,preference,list:() => fold(read()),forget,compact:() => edit(compactEvents)};
}
