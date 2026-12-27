import {readdir} from 'node:fs/promises';
import sharp from 'sharp';

// Generate local derivatives once per build. The original URLs remain usable for
// crawlers, sharing cards and browsers without responsive image support.
export async function buildResponsiveImages(write) {
  const variants = new Map();
  async function render(src, widths, small) {
    const image = sharp('dist'+src);
    const {width} = await image.metadata();
    const choices = new Map([[width,src]]);
    if (small) choices.set(640,small);
    await Promise.all(widths.filter(w=>w<width).map(async w=>{
      const url = src.replace('/assets/','/assets/resized/'+w+'/').replace(/\.(?:jpg|webp)$/,'.webp');
      const buffer = await image.clone().resize({width:w}).webp({quality:82,effort:3}).toBuffer();
      await write(url.slice(1),buffer);
      choices.set(w,url);
    }));
    const sorted = [...choices].sort(([a],[b])=>a-b);
    const set = {
      thumbnail: sorted[0][1],
      srcset: sorted.map(([w,url])=>url+' '+w+'w').join(', '),
    };
    variants.set(src,set);
    if (small) variants.set(small,set);
  }

  // Process one source at a time to bound native memory on CI runners.
  for (const file of await readdir('dist/assets/plates')) {
    await render('/assets/plates/'+file,[160,256,416,512]);
  }
  await render('/assets/content/publications/lidar-town.webp',[416,560,768,1080,1280]);
  await render('/assets/content/learning-chip/cover.jpg',[160,256,416,512,768,1080]);
  for (const folder of ['jiuzhaigou','chaoshan']) {
    const dir = '/assets/content/'+folder+'/';
    const files = await readdir('dist'+dir);
    for (const file of files) {
      if (!/-(1200|1600)\.webp$/.test(file)) continue;
      const small = file.replace(/-\d+\.webp$/,'-640.webp');
      await render(dir+file,[160,256,416,768,960,1200],files.includes(small) ? dir+small : undefined);
    }
  }
  return variants;
}

// A lazy image can use its actual layout width. Explicit sizes also cover the
// preload scanner, older browsers, and the eager illustration on article pages.
function slot(img) {
  // Use simple lengths here. WebKit may skip a sizes clause containing min().
  if (img.hasClass('work-art')) return '(max-width:436px) calc(100vw - 36px), (max-width:800px) 400px, 29vw';
  if (img.closest('.timeline-entry').length) return '(max-width:660px) 21vw, 120px';
  if (img.closest('.recent-notes,.reading-routes,.topic-shelf').length) return '(max-width:660px) 25vw, 200px';
  if (img.closest('.series-links').length) return '(max-width:520px) 44vw, 240px';
  if (img.closest('.series-episodes').length) return '(max-width:660px) 215px, 24vw';
  if (img.closest('.card-visual').length) return '(max-width:660px) 92vw, (max-width:1100px) 45vw, 30vw';
  if (img.closest('.math-index-lead').length) return '290px';
  const mobile = img.hasClass('ink-photo') ? '(max-width:660px) calc(100vw - 36px)' :
    '(max-width:448px) 58vw, (max-width:660px) 260px';
  return mobile+', (max-width:860px) 30vw, (max-width:1485px) 35vw, 520px';
}

export function applyResponsiveImages($, variants) {
  $('img[src]').each((_,element)=>{
    const img = $(element);
    const set = variants.get(img.attr('src'));
    if (!set || img.closest('picture').length) return;
    // Preserve explicit photo sizes. Auto sizing can collapse a shrink-to-fit
    // figure to the browser's 300px placeholder before it has been decoded.
    if (!img.attr('sizes')) {
      const lazy = img.attr('loading')==='lazy';
      img.attr('sizes',(lazy?'auto, ':'')+slot(img));
    }
    img.attr('srcset',set.srcset);
    img.attr('decoding','async');
  });
}
