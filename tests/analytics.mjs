import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import {chromium, expect} from '@playwright/test';
import {chromiumExecutable} from './browser-options.mjs';
import {shell} from '../scripts/templates.mjs';
import {site} from '../scripts/config.mjs';
import {localizePage} from '../scripts/i18n.mjs';
import {optimizePage} from '../scripts/seo.mjs';
import {readingPageId} from '../scripts/reading-config.mjs';

const token = '0123456789abcdef0123456789abcdef';
const subdomain = 'test-owner';
const endpoint = `https://feng-reading.${subdomain}.workers.dev/v1/read`;
const article = '/blog/human-memory-systems.html';
const readingScript = '/assets/reading-metrics.js';
const beaconScript = '/assets/analytics.js';
const tokenKey = 'CLOUDFLARE_WEB_ANALYTICS_TOKEN', workerKey = 'READING_WORKER_SUBDOMAIN';
function render(url, beacon, worker) {
  const previous = {[tokenKey]:process.env[tokenKey], [workerKey]:process.env[workerKey]};
  function configure(values) {
    for (const [key, value] of Object.entries(values)) {
      if (value === undefined) delete process.env[key];
      else process.env[key] = value;
    }
  }
  try {
    configure({[tokenKey]:beacon, [workerKey]:worker});
    // Keep the typing target in view. Focusing an offscreen input queues a
    // real scroll that can arrive after the virtual clock advances 50 seconds.
    const html = shell({url, title:'Analytics', body:'<main id="main">Article<input id="draft" style="position:fixed;top:0;left:0"></main>'});
    return optimizePage(localizePage(html, []), url, null, ['Analytics','统计','Reading','阅读']);
  } finally {
    configure(previous);
  }
}

const disabled = render(article);
for (const html of [disabled, render(article, '  ', '  '), render('/404.html', token, subdomain)]) {
  assert.ok(!html.includes(beaconScript) && !html.includes(readingScript));
}
for (const invalid of [tokenKey, '`token`', '<script>alert(1)</script>', '" onload="alert(1)']) {
  assert.throws(() => render(article, invalid), /32-character token/);
}
for (const invalid of ['Owner', 'owner.example', 'https://owner', '-owner', 'owner-', 'owner/path', 'x_y', 'x" onload="alert(1)', 'x'.repeat(64)]) {
  assert.throws(() => render(article, token, invalid), /READING_WORKER_SUBDOMAIN/);
}
const enabled = render(article, ` ${token}\n`, subdomain);
const beaconOnly = render(article, token);
const readingOnly = render(article, undefined, subdomain);
const home = render('/', undefined, subdomain);
assert.ok(!beaconOnly.includes(readingScript));
assert.ok(!readingOnly.includes(beaconScript));

const modules = new Map([
  [beaconScript, await fs.readFile('dist' + beaconScript, 'utf8')],
  [readingScript, await fs.readFile('dist' + readingScript, 'utf8')],
]);
const start = Date.parse('2026-01-01T17:00:00Z'); // January 2 in Shanghai, January 1 in the browser.
const firstDay = '2026-01-02';

function validate(request) {
  assert.equal(request.method(), 'POST');
  assert.match(request.headers()['content-type'], /^text\/plain(?:;|$)/i);
  assert.equal(request.headers().origin, site.url);
  assert.equal(request.headers().referer, undefined);
  const event = JSON.parse(request.postData());
  const {day, id, returning, page, foreground, active} = event;
  assert.match(day, /^\d{4}-\d\d-\d\d$/);
  assert.match(id, /^[a-f0-9]{32}$/);
  if ('returning' in event) {
    assert.equal(typeof returning, 'boolean');
    assert.deepEqual(event, {day, id, returning});
  } else {
    assert.match(page, /^[a-f0-9]{12}$/);
    assert.equal(page, readingPageId(article));
    assert.ok(Number.isInteger(foreground) && foreground >= 1 && foreground <= 86400);
    assert.ok(Number.isInteger(active) && active >= 0 && active <= foreground);
    assert.deepEqual(event, {day, id, page, foreground, active});
  }
  return event;
}

async function fixture(browser, {origin=site.url, html=enabled, privacy, blocked=false, failFirst=false}={}) {
  const context = await browser.newContext({serviceWorkers:'block', timezoneId:'UTC'});
  const page = await context.newPage(), errors=[], beacons=[], days=[], durations=[];
  page.on('pageerror', error => errors.push(error.message));
  await page.clock.install({time:new Date(start - 60000)});
  await page.clock.pauseAt(new Date(start));
  await page.addInitScript(({privacy, blocked}) => {
    if (privacy === 'GPC') Object.defineProperty(navigator, 'globalPrivacyControl', {value:true});
    if (privacy === 'DNT') Object.defineProperty(navigator, 'doNotTrack', {value:'1'});
    if (privacy === 'window DNT') Object.defineProperty(window, 'doNotTrack', {value:'1'});
    if (blocked) Object.defineProperty(window, 'localStorage', {get() { throw new DOMException('Storage blocked', 'SecurityError'); }});
    let visible = true, focused = true;
    Object.defineProperties(document, {
      hidden:{get:()=>!visible}, visibilityState:{get:()=>visible?'visible':'hidden'}, hasFocus:{value:()=>focused},
    });
    window.simulate = event => {
      if (event === 'show' || event === 'hide') {
        visible = event === 'show';
        document.dispatchEvent(new Event('visibilitychange'));
      } else {
        if (event === 'focus' || event === 'blur') focused = event === 'focus';
        window.dispatchEvent(new Event(event));
      }
    };
  }, {privacy, blocked});
  // Fulfill every resource locally, including both analytics destinations.
  await context.route('**/*', route => {
    const request = route.request(), address = new URL(request.url());
    const cors = {'Access-Control-Allow-Origin':site.url};
    if (request.url() === endpoint) {
      try {
        const event = validate(request);
        ('returning' in event ? days : durations).push(event);
      } catch (error) { errors.push(error.message); }
      const status = failFirst && days.length + durations.length === 1 ? 503 : 204;
      return route.fulfill({status, headers:cors});
    }
    if (request.url() === 'https://static.cloudflareinsights.com/beacon.min.js') {
      beacons.push(request);
      return route.fulfill({contentType:'text/javascript', headers:cors, body:'window.beaconLoaded = true;'});
    }
    if (address.origin !== origin || request.method() !== 'GET' ||
        !['document','script','stylesheet','image','font'].includes(request.resourceType())) {
      errors.push(`Unexpected request ${request.method()} ${request.url()}`);
      return route.abort();
    }
    if (request.isNavigationRequest()) return route.fulfill({contentType:'text/html', body:address.pathname === '/' ? home : html});
    const contentType = request.resourceType() === 'stylesheet' ? 'text/css' : 'text/javascript';
    return route.fulfill({contentType, body:modules.get(address.pathname) || ''});
  });
  const visit = path => page.goto(origin + path, {referer:'https://source.example/private', waitUntil:'networkidle'});
  const signal = event => page.evaluate(event => window.simulate(event), event);
  const close = async () => {
    await context.close();
    assert.deepEqual(errors, []);
  };
  return {page, days, durations, beacons, visit, signal, close};
}

const browser = await chromium.launch({executablePath:chromiumExecutable(),headless:true,args:['--no-sandbox']});
try {
  for (const scenario of [
    {name:'production', expectedBeacon:1, expectedDay:1},
    {name:'beacon only', html:beaconOnly, expectedBeacon:1},
    {name:'disabled', html:disabled},
    {name:'localhost preview', origin:'http://localhost:4173'},
    {name:'HTTPS preview', origin:'https://preview.example'},
    {name:'HTTP', origin:site.url.replace('https:', 'http:')},
    {name:'nonstandard port', origin:site.url+':8443'},
    {name:'navigator DNT', privacy:'DNT'},
    {name:'window DNT', privacy:'window DNT'},
    {name:'Global Privacy Control', privacy:'GPC'},
  ]) {
    const {name, expectedBeacon=0, expectedDay=0} = scenario;
    const {page, days, durations, beacons, visit, signal, close} = await fixture(browser, scenario);
    await visit(article);
    await page.clock.runFor(61000);
    await signal('hide');
    if (!expectedDay) assert.equal(await page.evaluate(()=>localStorage.length), 0, name);
    const beacon = page.locator('script[data-cf-beacon]');
    assert.equal(await beacon.count(), expectedBeacon, name);
    if (expectedBeacon) {
      assert.deepEqual(JSON.parse(await beacon.getAttribute('data-cf-beacon')), {token});
      assert.equal(await beacon.getAttribute('type'), 'module');
      assert.equal(await page.evaluate(()=>window.beaconLoaded), true);
    }
    await close();
    assert.equal(beacons.length, expectedBeacon, name);
    assert.equal(days.length, expectedDay, name);
    assert.equal(durations.length > 0, Boolean(expectedDay), name);
  }

  {
    const {page, days, durations, beacons, visit, signal, close} = await fixture(browser, {html:readingOnly});
    await visit(article + '?source=private-query#private-fragment');
    assert.equal(await page.evaluate(() => document.referrer), 'https://source.example/private');
    assert.equal(await page.locator(`script[src="${readingScript}"]`).getAttribute('type'), 'module');
    assert.equal(days.length, 1);
    assert.deepEqual(days[0], {day:firstDay, id:days[0].id, returning:false});
    await page.clock.runFor(10000);
    await page.focus('#draft');
    await page.keyboard.type('private input');
    assert.equal(await page.evaluate(() => window.scrollY), 0, 'typing must not trigger scroll activity');
    await page.clock.runFor(50000);
    await expect.poll(() => durations.at(-1)?.foreground).toBe(60);
    const {id, page:code} = durations[0];
    assert.notEqual(id, days[0].id);
    const snapshot = (foreground, active) => ({day:firstDay, id, page:code, foreground, active});
    assert.deepEqual(durations, [snapshot(60, 60)]);
    await page.clock.runFor(30000);
    await signal('hide');
    await expect.poll(() => durations.at(-1)).toEqual(snapshot(90, 70));
    await page.clock.runFor(60000);
    await signal('show');
    await page.clock.runFor(5000);
    await signal('blur');
    await expect.poll(() => durations.at(-1)).toEqual(snapshot(95, 75));
    await page.clock.runFor(60000);
    await signal('focus');
    await page.clock.runFor(4000);
    await signal('pagehide');
    await expect.poll(() => durations.at(-1)).toEqual(snapshot(99, 79));
    await signal('pagehide');
    await visit(article);
    assert.deepEqual(durations, [snapshot(60, 60), snapshot(90, 70), snapshot(95, 75), snapshot(99, 79)]);
    await page.clock.runFor(3000);
    await signal('pagehide');
    await expect.poll(() => durations.at(-1)?.foreground).toBe(3);
    assert.notEqual(durations.at(-1).id, id);
    assert.equal(durations.at(-1).page, code);
    await close();
    assert.equal(days.length, 1, 'an acknowledged browser-day is not sent again');
    assert.equal(beacons.length, 0);
  }

  {
    const {page, days, visit, close} = await fixture(browser, {html:readingOnly, failFirst:true});
    await visit('/');
    await visit(article);
    assert.equal(days.length, 2);
    assert.deepEqual(days[1], days[0], 'retry a failed site-wide record with the original id');
    assert.deepEqual(await page.evaluate(() => JSON.parse(localStorage.getItem('feng-reading-day'))), {day:firstDay});
    await close();
  }

  {
    const {page, days, durations, visit, signal, close} = await fixture(browser, {html:readingOnly});
    await page.clock.setSystemTime(new Date('2026-01-02T15:59:55Z'));
    await visit(article);
    await page.clock.runFor(12000);
    await signal('hide');
    await expect.poll(() => [days.length, durations.length]).toEqual([2, 2]);
    await close();
    assert.deepEqual(days.map(({day, returning}) => [day, returning]), [[firstDay, false], ['2026-01-03', true]]);
    assert.deepEqual(durations.map(({day, foreground, active}) => [day, foreground, active]).sort(),
      [[firstDay, 5, 5], ['2026-01-03', 7, 7]], 'split at Shanghai midnight');
    assert.equal(new Set([...days, ...durations].map(record => record.id)).size, 4);
  }

  {
    const {page, days, durations, visit, signal, close} = await fixture(browser, {html:readingOnly});
    for (const [offset, day, returning] of [[0, firstDay, false], [30, '2026-02-01', true], [61, '2026-03-04', false]]) {
      await page.goto('about:blank');
      await page.clock.setSystemTime(new Date(start + offset * 86400000));
      await visit('/');
      assert.equal(days.at(-1)?.day, day);
      assert.equal(days.at(-1).returning, returning);
      await page.clock.runFor(61000);
      await signal('hide');
    }
    await close();
    assert.equal(new Set(days.map(record => record.id)).size, 3);
    assert.deepEqual(durations, [], 'non-articles never report reading times');
  }

  {
    const {page, days, visit, signal, close} = await fixture(browser, {html:readingOnly, blocked:true});
    await visit(article);
    await page.clock.runFor(61000);
    await signal('hide');
    await close();
    assert.deepEqual(days, [], 'blocked storage cannot establish a new or returning browser');
  }
  console.log('Analytics checks passed for configuration, privacy, reading time and returning browsers. All requests were intercepted.');
} finally {
  await browser.close();
}
