// Keep the anatomical assets out of the initial article load.
for (const root of document.querySelectorAll('[data-brain-viewer]')) {
  const poster = root.querySelector('.brain-poster');
  const localize = () => {
    const lang = document.documentElement.dataset.language || 'both';
    for (const node of [poster, root.querySelector('canvas')]) {
      const text = lang === 'both' ? `${node.dataset.labelEn} / ${node.dataset.labelZh}` : node.dataset[lang === 'zh' ? 'labelZh' : 'labelEn'];
      if (node === poster) node.alt = text;
      else node.setAttribute('aria-label', text);
    }
  };
  localize();
  window.addEventListener('languagechange', localize);
  const observer = new IntersectionObserver(async entries => {
    if (!entries.some(entry => entry.isIntersecting)) return;
    observer.disconnect();
    root.dataset.brainState = 'loading';
    try {
      const {mountBrain} = await import('./brain-renderer.js');
      root.brainViewer = await mountBrain(root);
    } catch {
      root.dataset.brainState = 'fallback';
    }
  }, {rootMargin: '300px'});
  observer.observe(root);
}
