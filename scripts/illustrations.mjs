import sharp from 'sharp';
import {escape as e} from './config.mjs';

import {diagram} from './plates.mjs';
import {systems} from './systems-plates.mjs';
import {math} from './math-plates.mjs';
import {science} from './science-plates.mjs';
import {finance} from './finance-plates.mjs';

const drawings = new Map(Object.entries({...systems,...math,...science,...finance}));
export const artwork = key => drawings.has(key) ? '/assets/plates/'+key+'.webp' : '';
export const articleImage = post => artwork(post.slug) || post.cover || '';
export function plate(src, {eager=false}={}) {
  if (!src) return '';
  const photo = !src.startsWith('/assets/plates/');
  return `<img class="ink-plate${photo?' ink-photo':''}" src="${e(src)}" alt="" width="600" height="400" ${eager?'fetchpriority="high"':'loading="lazy"'} decoding="async">`;
}

// Rasterise each drawing separately. The responsive image builder reads these
// full-size WebPs after this step, just like the original travel photographs.
export async function buildIllustrations(write) {
  for (const [slug,draw] of drawings) {
    const source = Buffer.from(diagram(draw()));
    const file = await sharp(source).webp({lossless:true,effort:3}).toBuffer();
    await write(artwork(slug).slice(1),file);
  }
}
