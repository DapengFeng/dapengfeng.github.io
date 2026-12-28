// This script is linked only by an explicitly configured production build.
const config = document.querySelector('script[data-reading-subdomain]')?.dataset;
const optedOut = navigator.globalPrivacyControl === true ||
  navigator.doNotTrack === '1' || window.doNotTrack === '1';
if (config && location.origin === 'https://dapengfeng.github.io' && self === top &&
    !optedOut && /^[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?$/.test(config.readingSubdomain)) {
  start(config.readingSubdomain, config.readingPage);
}

function start(subdomain, page) {
  const endpoint = 'https://feng-reading.' + subdomain + '.workers.dev/v1/read';
  const article = /^[0-9a-f]{12}$/.test(page);
  const dayMs = 86400000, offset = 8 * 3600000;
  const dateAt = wall => new Date(wall + offset).toISOString().slice(0, 10);
  const newId = () => crypto.randomUUID().replaceAll('-', '');
  const storageKey = 'feng-reading-day';

  async function send(snapshot) {
    try {
      const result = await fetch(endpoint, {
        method: 'POST', mode: 'cors', credentials: 'omit', referrerPolicy: 'no-referrer',
        redirect: 'error', keepalive: true, cache: 'no-store',
        headers: {'Content-Type': 'text/plain;charset=UTF-8'},
        body: JSON.stringify(snapshot),
      });
      return result.ok;
    } catch {
      // Readable even when the network or a content blocker refuses the request.
      return false;
    }
  }

  // A successful day needs only a date. An unacknowledged day may retry with
  // its original id. Never associate a browser-day id with a particular page.
  function recordDay(day) {
    function locked(fn) {
      return navigator.locks ? navigator.locks.request(storageKey, fn) : Promise.resolve().then(fn);
    }
    locked(() => {
      const previous = JSON.parse(localStorage.getItem(storageKey) || 'null');
      if (previous?.day === day) {
        if (/^[a-f0-9]{32}$/.test(previous.id) && typeof previous.returning === 'boolean') {
          return {day, id: previous.id, returning: previous.returning};
        }
        return;
      }
      const age = (Date.parse(day) - Date.parse(previous?.day)) / dayMs;
      const next = {day, id: newId(), returning: age > 0 && age <= 30};
      localStorage.setItem(storageKey, JSON.stringify(next));
      return next;
    }).then(async pending => {
      if (!pending || !await send(pending)) return;
      await locked(() => {
        if (JSON.parse(localStorage.getItem(storageKey) || 'null')?.id === pending.id) {
          localStorage.setItem(storageKey, JSON.stringify({day}));
        }
      });
    }).catch(() => {
      // No storage means unknown repeat status, not a new reader.
    });
  }

  let day, id, timer, since = null, deadline = 0;
  let foreground = 0, active = 0, lastSent = 0;
  function beginDay(date) {
    day = date;
    recordDay(day);
    id = article ? newId() : null;
    foreground = active = lastSent = 0;
  }

  function addUntil(now) {
    foreground += Math.max(0, now - since);
    active += Math.max(0, Math.min(now, deadline) - since);
    since = now;
  }

  function flush() {
    const seconds = Math.min(86400, Math.floor(foreground / 1000));
    if (!article || seconds <= lastSent) return;
    lastSent = seconds;
    // Cumulative values tolerate retries and out-of-order heartbeats.
    send({day, id, page, foreground: seconds, active: Math.min(seconds, Math.floor(active / 1000))});
  }

  function advance() {
    const now = performance.now(), wall = Date.now(), today = dateAt(wall);
    if (today !== day) {
      // Split a foreground interval at Beijing midnight. Each day gets fresh ids.
      addUntil(Math.max(since, now - (wall + offset) % dayMs));
      flush();
      beginDay(today);
    }
    addUntil(now);
  }

  function resume() {
    if (since !== null || document.visibilityState !== 'visible' || !document.hasFocus()) return;
    const today = dateAt(Date.now());
    if (day !== today) beginDay(today);
    since = performance.now();
    deadline = since + 60000;
    timer = setInterval(() => { advance(); flush(); }, 60000);
  }

  function pause() {
    if (since === null) return;
    clearInterval(timer);
    advance();
    flush();
    since = null;
  }

  function activity() {
    if (since === null) return;
    advance();
    deadline = since + 60000;
  }
  if (article) {
    for (const type of ['scroll', 'keydown', 'pointerdown', 'wheel']) {
      window.addEventListener(type, activity, {passive: true, capture: true});
    }
  }
  window.addEventListener('focus', resume);
  window.addEventListener('blur', pause);
  window.addEventListener('pagehide', pause);
  window.addEventListener('pageshow', resume);
  document.addEventListener('visibilitychange', () => {
    if (document.visibilityState === 'visible') resume();
    else pause();
  });
  resume();
}
