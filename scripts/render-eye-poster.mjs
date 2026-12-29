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
  await page.goto(`http://localhost:${server.address().port}/blog/human-visual-system.html`);
  await page.locator('.eye-stage').scrollIntoViewIfNeeded();
  await page.waitForFunction(() => document.querySelector('[data-eye-viewer]').eyeViewer, {}, {timeout: 90000});
  const png = await page.evaluate(() => {
    const {renderer, camera, scene} = document.querySelector('[data-eye-viewer]').eyeViewer;
    renderer.setPixelRatio(1);
    renderer.setSize(1440, 960, false);
    camera.aspect = 1.5;
    camera.updateProjectionMatrix();
    renderer.render(scene, camera);
    return renderer.domElement.toDataURL('image/png').split(',')[1];
  });
  await sharp(Buffer.from(png, 'base64')).webp({quality: 90}).toFile('content/assets/vision/eye-cutaway.webp');
  console.log('Rendered eye cutaway poster: content/assets/vision/eye-cutaway.webp (1440 × 960). Rebuild before previewing.');
} finally {
  await browser.close();
  server.close();
}
