// Run after npm run build. This is a maintenance command, not a build dependency.
import {chromium} from '@playwright/test';
import {once} from 'node:events';
import sharp from 'sharp';
import {serve} from './serve.mjs';

const server = serve(0);
if (!server.listening) await once(server, 'listening');
const browser = await chromium.launch({headless: true, args: ['--no-sandbox', '--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader']});
try {
  const page = await browser.newPage({viewport: {width: 1440, height: 1000}});
  await page.goto(`http://localhost:${server.address().port}/blog/human-memory-systems.html`);
  await page.locator('.brain-stage').scrollIntoViewIfNeeded();
  await page.waitForFunction(() => document.querySelector('[data-brain-viewer]').brainViewer, {}, {timeout: 90000});
  const png = await page.evaluate(() => {
    const {renderer, camera, renderFrame} = document.querySelector('[data-brain-viewer]').brainViewer;
    renderer.setPixelRatio(1);
    renderer.setSize(1200, 1200, false);
    camera.aspect = 1;
    camera.position.normalize().multiplyScalar(4.2);
    camera.updateProjectionMatrix();
    camera.lookAt(0, 0, 0);
    renderFrame();
    return renderer.domElement.toDataURL('image/png').split(',')[1];
  });
  await sharp(Buffer.from(png, 'base64')).webp({quality: 90}).toFile('content/assets/memory/brain-poster.webp');
  console.log('Rendered fsaverage brain poster: content/assets/memory/brain-poster.webp (1200 × 1200). Rebuild before previewing.');
} finally {
  await browser.close();
  server.close();
}
