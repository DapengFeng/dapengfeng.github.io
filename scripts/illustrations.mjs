import sharp from 'sharp';
import {escape as e} from './config.mjs';

// Each row of the contact sheet is read left to right. Only the individual
// plates are served, so opening one article never downloads the other eight.
const sheets = {
  systems: [
    'pytorch-01-what-is-pytorch',
    'pytorch-02-tensor-strides-storage',
    'pytorch-03-operator-dispatch',
    'pytorch-04-autograd-engine',
    'pytorch-05-cuda-streams-timing',
    'pytorch-06-compile-and-codegen',
    'pytorch-07-operator-schema-and-codegen',
    'cuda-rust-two-tracks-blog',
    'rust-vs-cpp-blog',
  ],
  math: [
    'optimizers-01-gradient-and-momentum',
    'optimizers-02-adaptive-steps',
    'optimizers-03-lion',
    'optimizers-04-sophia',
    'optimizers-05-matrix-geometry',
    'optimizers-06-comparing-training-runs',
    'matrix-multiplication',
    'fast-matrix-vector-products',
    'frank-wolfe-algorithm',
  ],
  physics: [
    'tesla-roadster-2-physics',
    'roadster-02-battery-to-wheel-power',
    'roadster-03-four-contact-patches',
    'roadster-04-cold-gas-impulse',
    'roadster-05-force-allocation',
    'roadster-06-thermal-repeatability',
    'icecube-neutrinos-nobel-2026',
    'waves-and-phase',
    'dgx-spark-vs-mac-studio-local-llm',
  ],
  accounts: [
    'financial-statements-01-three-statements',
    'financial-statements-02-owner-earnings',
    'financial-statements-03-returns-and-capital-allocation',
    'financial-statements-04-management-incentives',
    'financial-statements-05-liquidity-risk',
    'financial-statements-06-value-and-price',
    'financial-statements-07-annual-report-practice',
    'financial-statements-08-cpic-profit-quality',
    'financial-statements-09-nci-new-business-value',
  ],
  markets: [
    'financial-statements-10-pingan-capital-allocation',
    'financial-statements-11-china-life-asset-liability',
    'financial-statements-12-picc-underwriting-discipline',
    'financial-statements-13-insurer-comparison',
    'smart-money-concepts',
    'kronos-financial-foundation-model',
    'futures-trading-and-arbitrage',
    'llm-deployment-roi',
    'benchmark-with-evidence',
  ],
  library: [
    'human-memory-systems',
    'spike_notes',
    'symmetric-storage-gaxpy',
    'band-storage-gaxpy',
    'series-optimizer-methods',
    'series-reading-financial-statements',
    'series-roadster-engineering',
    'series-pytorch-internals',
    'daily-math',
  ],
};
const featured = ['cartgs','human-visual-system','parallel-libraries-dense-sparse'];
const keys = new Set([...Object.values(sheets).flat(),...featured]);
export const artwork = key => keys.has(key) ? '/assets/plates/'+key+'.webp' : '';
export const featuredArt = index => artwork(featured[index]);
export const articleImage = post => artwork(post.slug) || post.cover || '';
export function plate(src, {eager=false}={}) {
  if (!src) return '';
  const photo = !src.startsWith('/assets/plates/');
  return `<img class="ink-plate${photo?' ink-photo':''}" src="${e(src)}" alt="" width="600" height="400" ${eager?'fetchpriority="high"':'loading="lazy"'} decoding="async">`;
}

// Gaps between drawings vary slightly. Cut in the gutters, in source pixels.
const gutters = {
  systems:[342,660], math:[328,654], physics:[344,659],
  accounts:[321,642], markets:[338,638], library:[341,644],
};
export async function buildIllustrations(write) {
  async function split(file,ids,breaks=[]) {
    const source=sharp(file);
    const {width,height}=await source.metadata();
    const edges=[0,...breaks,height];
    if (ids.length!==3*(edges.length-1)) throw Error('Invalid illustration sheet '+file);
    for (const [i,id] of ids.entries()) {
      const col=i%3,row=Math.floor(i/3);
      const left=Math.round(width*col/3),top=edges[row];
      const image=source.clone().extract({left,top,
        width:Math.round(width*(col+1)/3)-left,
        height:edges[row+1]-top});
      await write(artwork(id).slice(1),await image.webp({quality:94}).toBuffer());
    }
  }
  for(const [name,ids] of Object.entries(sheets)) await split('content/illustrations/'+name+'.webp',ids,gutters[name]);
  await split('content/assets/profile/works.webp',featured);
}
