import test from 'node:test';
import assert from 'node:assert/strict';
import {mkdtempSync, rmSync, symlinkSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {parseContent} from '../scripts/content.mjs';
import {readManuscript, reviewPassages} from '../scripts/heuristics/manuscript.mjs';
import {writingDecisions} from '../scripts/heuristics/writing.mjs';

function fixture(t) {
  const dir = mkdtempSync(join(tmpdir(), 'manuscript-'));
  t.after(() => rmSync(dir, {recursive:true, force:true}));
  return dir;
}

test('writing review can inspect one unfinished draft without making it publishable', async t => {
  const dir = fixture(t);
  const file = join(dir, 'draft_2.html');
  writeFileSync(join(dir, 'other.html'), '<script id="article-metadata">broken');
  writeFileSync(file, `<script id="article-metadata" type="application/json">
    {"draft":true,"category":"systems","title":"新稿","series":{"id":"test","part":2}}
    </script><body><h2><span data-lang="en">First</span><span data-lang="zh">起点</span></h2>
    <div data-lang="zh"><p>只有<strong>第一段</strong>。</p></div>
    <pre><code>sample</code></pre><div id="matrix-lab"></div>`);
  const post = readManuscript('draft_2', dir);
  assert.equal(post.draft, true);
  assert.deepEqual(post.headings, [{level:2,titleZh:'起点'}]);
  const [review] = writingDecisions([post]);
  assert.equal(review.title, '新稿');
  assert.deepEqual(review.actions.map(a => a.id), ['mechanism','evidence','code','demo','continuity']);
  assert.deepEqual(reviewPassages(post), ['中文开头  只有第一段。']);
  assert.equal(await parseContent(file), null);
});

test('only a single local regular file can be selected', t => {
  const dir = fixture(t);
  for (const bad of ['../note','./note','a/b','a\\b','%2e%2e','..','a.html','','-a','a\n',null, ['a']]) {
    assert.throws(() => readManuscript(bad,dir), /Invalid manuscript slug/);
  }
  symlinkSync('unrelated.html', join(dir,'redirect.html'));
  assert.throws(() => readManuscript('redirect',dir), /regular manuscript/);
  assert.throws(() => readManuscript('unknown',dir), {code:'ENOENT'});
});

test('review shows excerpts from prose, excluding controls, captions, code blocks and hidden content', () => {
  const html = `<div class="controls"><p data-lang="zh">按钮</p></div>
    <nav><p data-lang="zh">导航</p></nav>
    <pre><code><p data-lang="zh">示例</p></code></pre>
    <p data-lang="zh"><code>const a</code></p>
    <p data-lang="zh">开始<code>const a</code>。</p><p data-lang="en">Open.</p>
    <p><span data-lang="zh">结尾。</span><span data-lang="en">Close.</span></p>
    <figure><figcaption><p data-lang="en">Caption</p></figcaption></figure>
    <aside><p data-lang="en">Aside</p></aside>
    <p data-lang="zh" hidden>隐藏</p><p data-lang="en"><button>Click</button></p>`;
  assert.deepEqual(reviewPassages({html}), ['中文开头  开始const a。','中文收尾  结尾。','英文开头  Open.','英文收尾  Close.']);
  assert.deepEqual(reviewPassages({html:''}), []);
});

test('review keeps inline code and TeX in each language without leaking or duplicating fragments', () => {
  const html = String.raw`<p>
      <span data-lang="zh">固定 B，再看 <code>Y = AB</code>。</span>
      <span data-lang="en">Hold B fixed and watch <code>Y = AB</code>.</span>
    </p>
    <div data-lang="en"><p>Require <span data-display="inline" data-math="x &lt; y"></span> for <code>f(x)</code>.</p></div>
    <div data-lang="zh"><p>取 <span data-math="\theta_t" data-display="inline"></span>，计算 <code>f(x)</code>。</p></div>`;
  assert.deepEqual(reviewPassages({html}), [
    '中文开头  固定 B，再看 Y = AB。', String.raw`中文收尾  取 \theta_t，计算 f(x)。`,
    '英文开头  Hold B fixed and watch Y = AB.', '英文收尾  Require x < y for f(x).',
  ]);
});

test('shared inline terms stay between their translated phrases in one paragraph', () => {
  const html = `<p><span data-lang="en">Check </span><span data-lang="zh">检查 </span><code>x</code>
    <span data-lang="en">first.</span><span data-lang="zh">的值。</span></p>`;
  assert.deepEqual(reviewPassages({html}), ['中文开头  检查 x 的值。','英文开头  Check x first.']);
});

test('technical and travel manuscripts produce four bounded excerpts without freezing the prose', () => {
  for (const [slug, category] of [['heuristic-learning','systems'], ['chaoshan-streets-and-sea','travel']]) {
    const post = readManuscript(slug);
    assert.equal(post.category,category);
    const lines = reviewPassages(post);
    assert.equal(lines.length,4);
    assert.match(lines[0], /^中文开头  .*\p{Script=Han}/u);
    assert.match(lines[1], /^中文收尾  .*\p{Script=Han}/u);
    assert.match(lines[2], /^英文开头  .*[a-z]/);
    assert.match(lines[3], /^英文收尾  .*[a-z]/);
    assert.ok(lines.every(line => line.length < 160));
  }
});
