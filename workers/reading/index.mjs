const origin = 'https://dapengfeng.github.io';
const bodyLimit = 512;
const grace = 15 * 60 * 1000;

function beijingDay(time) {
  return new Date(time + 8 * 3600 * 1000).toISOString().slice(0, 10);
}

function reply(status) {
  return new Response(null, {status, headers: {
    'Access-Control-Allow-Origin': origin,
    'Cache-Control': 'no-store',
    Vary: 'Origin'
  }});
}

// Enforce the byte limit even for requests without a Content-Length.
async function readEvent(request) {
  if (Number(request.headers.get('Content-Length')) > bodyLimit) return undefined;
  if (!request.body) return null;
  const buffer = new Uint8Array(bodyLimit);
  let size = 0;
  for await (const chunk of request.body) {
    if (size + chunk.byteLength > bodyLimit) return undefined;
    buffer.set(chunk, size);
    size += chunk.byteLength;
  }
  return JSON.parse(new TextDecoder('utf-8', {fatal: true}).decode(buffer.subarray(0, size)));
}

function validEvent(event, now) {
  if (!event || typeof event !== 'object' || Array.isArray(event)) return false;
  const {day, id, returning, page, foreground, active} = event;
  if (day !== beijingDay(now) && day !== beijingDay(now - grace)) return false;
  if (typeof id !== 'string' || !/^[a-f0-9]{32}$/.test(id)) return false;
  const fields = Object.keys(event).length;
  if (fields === 3) return typeof returning === 'boolean';
  return fields === 5 && typeof page === 'string' && /^[a-f0-9]{12}$/.test(page)
    && Number.isInteger(foreground) && foreground >= 1 && foreground <= 86400
    && Number.isInteger(active) && active >= 0 && active <= foreground;
}

function record(db, {day, id, returning, page, foreground, active}) {
  if (returning !== undefined) {
    return db.prepare(`
      INSERT INTO recent_visits (day, id, is_returning) VALUES (?, ?, ?)
      ON CONFLICT (day, id) DO NOTHING
    `).bind(day, id, Number(returning)).run();
  }
  // A view stays on its original article. Ignore stale or identical snapshots.
  return db.prepare(`
    INSERT INTO recent_views (day, id, page, foreground, active) VALUES (?, ?, ?, ?, ?)
    ON CONFLICT (day, id) DO UPDATE SET
      foreground = excluded.foreground, active = excluded.active
    WHERE page = excluded.page AND foreground <= excluded.foreground AND active <= excluded.active
      AND (foreground < excluded.foreground OR active < excluded.active)
  `).bind(day, id, page, foreground, active).run();
}

export default {
  async fetch(request, env) {
    if (request.headers.get('Origin') !== origin) return new Response(null, {status: 403});
    const url = new URL(request.url);
    if (url.href !== url.origin + '/v1/read') return reply(404);
    if (request.method !== 'POST') return reply(405);
    const type = request.headers.get('Content-Type') ?? '';
    if (!/^text\/plain(?:\s*;\s*charset\s*=\s*(?:utf-8|"utf-8"))?$/i.test(type)) return reply(415);
    if (request.headers.get('DNT') === '1' || request.headers.get('Sec-GPC') === '1') return reply(204);

    let event;
    try {
      event = await readEvent(request);
    } catch {
      return reply(400);
    }
    if (event === undefined) return reply(413);
    if (!validEvent(event, Date.now())) return reply(400);
    try {
      await record(env.DB, event);
      return reply(204);
    } catch {
      return reply(503);
    }
  },

  async scheduled(controller, env) {
    const earliest = beijingDay(controller.scheduledTime - grace);
    await env.DB.batch([
      env.DB.prepare('DELETE FROM recent_visits WHERE day < ?').bind(earliest),
      env.DB.prepare('DELETE FROM recent_views WHERE day < ?').bind(earliest)
    ]);
  }
};
