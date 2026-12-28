import {createHash} from 'node:crypto';

// Stable public article codes. The report resolves the same paths locally.
export function readingPageId(pathname) {
  return createHash('sha256').update(pathname).digest('hex').slice(0,12);
}

export function readingScript(pathname,subdomain=process.env.READING_WORKER_SUBDOMAIN) {
  const label=subdomain?.trim();
  if (!label || pathname==='/404.html') return '';
  if (!/^[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?$/.test(label)) {
    throw Error('READING_WORKER_SUBDOMAIN must be the single lowercase account label in feng-reading.<label>.workers.dev');
  }
  const page=/^\/blog\/[\w-]+\.html$/.test(pathname) ? readingPageId(pathname) : '';
  return `<script type="module" src="/assets/reading-metrics.js" data-reading-subdomain="${label}" data-reading-page="${page}"></script>`;
}
