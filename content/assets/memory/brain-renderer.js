import * as T from '/assets/three.module.min.js';

// Mesh coordinates are normalized together, never per structure: their spatial
// relationships and relative sizes remain those of the source anatomical atlas.
async function loadAnatomy() {
  const metadata = await fetch(new URL('brain-mesh.json', import.meta.url));
  if (!metadata.ok) throw new Error('Anatomical mesh unavailable');
  const manifest = await metadata.json();
  const compressed = typeof DecompressionStream !== 'undefined' && manifest.compressedBuffer;
  const dataURL = new URL(compressed || manifest.buffer, import.meta.url);
  dataURL.searchParams.set('v', manifest.sha256.slice(0, 12));
  const response = await fetch(dataURL);
  if (!response.ok) throw new Error('Anatomical mesh unavailable');
  let buffer = await response.arrayBuffer();
  const bytes = new Uint8Array(buffer);
  // Some servers decode Content-Encoding themselves; only decompress gzip bytes.
  if (compressed && bytes[0] === 0x1f && bytes[1] === 0x8b) {
    buffer = await new Response(new Blob([buffer]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
  }
  if (buffer.byteLength !== manifest.byteLength) throw new Error('Incomplete anatomical mesh');
  let occlusion = null;
  try {
    const aoURL = new URL('brain-occlusion.bin', import.meta.url);
    aoURL.searchParams.set('v', manifest.sha256.slice(0, 12));
    const aoResponse = await fetch(aoURL);
    if (aoResponse.ok) {
      const data = new Uint8Array(await aoResponse.arrayBuffer());
      const meshHash = [...data.slice(0, 32)].map(n => n.toString(16).padStart(2, '0')).join('');
      if (meshHash === manifest.sha256 && data.length === 32 + manifest.parts.reduce((sum, part) => sum + part.vertexCount, 0)) occlusion = data.subarray(32);
    }
  } catch { /* The geometry remains readable without the optional baked shading. */ }
  const group = new T.Group(), meshes = [];
  let vertexOffset = 0;
  for (const part of manifest.parts) {
    const geometry = new T.BufferGeometry();
    geometry.setAttribute('position', new T.BufferAttribute(new Float32Array(buffer, part.positionOffset, part.vertexCount * 3), 3));
    geometry.setIndex(new T.BufferAttribute(new Uint32Array(buffer, part.indexOffset, part.indexCount), 1));
    geometry.computeVertexNormals();
    geometry.computeBoundingBox();
    geometry.computeBoundingSphere();
    const hip = part.id.includes('hippocampus');
    const material = new T.MeshStandardMaterial({color: hip ? '#cd4e30' : '#96abb7', roughness: hip ? .5 : .61, metalness: 0});
    if (occlusion) {
      geometry.setAttribute('brainVisibility', new T.Uint8BufferAttribute(occlusion.subarray(vertexOffset, vertexOffset + part.vertexCount), 1, true));
      material.onBeforeCompile = shader => {
        shader.vertexShader = shader.vertexShader.replace('#include <common>', '#include <common>\nattribute float brainVisibility;\nvarying float vBrainVisibility;').replace('#include <begin_vertex>', '#include <begin_vertex>\nvBrainVisibility = brainVisibility;');
        shader.fragmentShader = shader.fragmentShader.replace('#include <common>', '#include <common>\nvarying float vBrainVisibility;').replace('#include <aomap_fragment>', '#include <aomap_fragment>\nreflectedLight.indirectDiffuse *= mix(0.4, 1.0, vBrainVisibility);');
      };
      material.customProgramCacheKey = () => 'brain-baked-visibility-v1';
    }
    vertexOffset += part.vertexCount;
    const mesh = new T.Mesh(geometry, material);
    mesh.name = part.id;
    mesh.userData = {...part, hippocampus: hip};
    mesh.castShadow = true;
    mesh.receiveShadow = true;
    group.add(mesh);
    meshes.push(mesh);
  }
  return {group, meshes, manifest};
}

export async function mountBrain(root) {
  const stage = root.querySelector('.brain-stage'), canvas = stage.querySelector('canvas'), poster = root.querySelector('.brain-poster');
  const controls = [...root.querySelectorAll('button,input')];
  const opacity = root.querySelector('[data-brain-opacity]');
  const ruler = stage.querySelector('.brain-ruler');
  const setEnabled = enabled => controls.forEach(button => { button.disabled = !enabled; });
  const fallback = () => {
    root.dataset.brainState = 'fallback';
    root.dataset.view = 'location';
    root.querySelectorAll('[data-brain-view]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.brainView === 'location')));
    root.querySelectorAll('[data-brain-explanation]').forEach(node => { node.hidden = node.dataset.brainExplanation !== 'location'; });
    poster.hidden = false;
    canvas.hidden = true;
    setEnabled(false);
  };
  let renderer, anatomy;
  try {
    renderer = new T.WebGLRenderer({canvas, antialias: true, alpha: true, powerPreference: 'low-power', preserveDrawingBuffer: true});
    anatomy = await loadAnatomy();
  } catch (error) {
    renderer?.dispose();
    fallback();
    throw error;
  }
  renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2));
  renderer.outputColorSpace = T.SRGBColorSpace;
  renderer.toneMapping = T.ACESFilmicToneMapping;
  renderer.toneMappingExposure = .96;
  renderer.setClearColor('#f7f8f5', 0);
  renderer.shadowMap.enabled = true;
  renderer.shadowMap.type = T.PCFSoftShadowMap;
  renderer.shadowMap.autoUpdate = false;
  const scene = new T.Scene(), camera = new T.OrthographicCamera(-1, 1, 1, -1, .01, 40);
  scene.add(anatomy.group);
  scene.add(new T.HemisphereLight('#fff8ec', '#69746d', .85));
  const key = new T.DirectionalLight('#fff3e0', 3);
  key.position.set(-3, 4, -.8);
  key.castShadow = true;
  key.shadow.mapSize.set(2048, 2048);
  Object.assign(key.shadow.camera, {left: -1.2, right: 1.2, top: 1.2, bottom: -1.2, near: .1, far: 12});
  key.shadow.normalBias = .0012;
  key.shadow.bias = -.00003;
  scene.add(key);
  const fill = new T.DirectionalLight('#e4ece5', .7);
  fill.position.set(-1, 1, 4);
  scene.add(fill);
  const rim = new T.DirectionalLight('#fff7dc', .8);
  rim.position.set(1, 3, -4);
  scene.add(rim);

  // A single fade over the opaque cortex preserves the depth of the folds.
  // Drawing translucent triangles individually would darken overlapping sulci.
  const veil = new T.Scene(), veilCamera = new T.OrthographicCamera(-1, 1, 1, -1, 0, 1);
  const paper = new T.MeshBasicMaterial({color: '#f7f8f5', transparent: true, toneMapped: false, depthWrite: false, depthTest: false});
  const sheet = new T.Mesh(new T.PlaneGeometry(2, 2), paper);
  veil.add(sheet);
  const detail = new T.Scene();
  detail.add(new T.HemisphereLight('#fff8ea', '#aad1e7', 1.35));
  const detailLight = new T.DirectionalLight('#fff3eb', 2.9);
  detailLight.position.set(-2, 4, 3);
  detail.add(detailLight);
  const hipMeshes = anatomy.meshes.filter(mesh => mesh.userData.hippocampus);
  detail.add(...hipMeshes);
  const hipBox = new T.Box3();
  const labels = hipMeshes.map(mesh => {
    const {boundingBox, attributes: {position}} = mesh.geometry;
    hipBox.union(boundingBox);
    // Use the centroid of actual mesh vertices, in the common atlas coordinates.
    const center = new T.Vector3(), vertex = new T.Vector3();
    for (let i = 0; i < position.count; i++) center.add(vertex.fromBufferAttribute(position, i));
    center.divideScalar(position.count);
    return {center, node: stage.querySelector(`[data-brain-side="${mesh.name}"]`)};
  });
  const hipCenter = hipBox.getCenter(new T.Vector3());
  const target = new T.Vector3();
  let view, yaw, pitch, distance, baseDistance;
  let raf = 0, visible = true, lost = false, disposed = false, initializing = true, width = 0, height = 0;
  const clamp = T.MathUtils.clamp;
  const listeners = new AbortController();
  const listen = (node, type, callback, options = {}) => node.addEventListener(type, callback, {...options, signal: listeners.signal});

  function renderFrame() {
    if (view === 'hippocampus') return renderer.render(detail, camera);
    renderer.render(scene, camera);
    if (view === 'location') {
      renderer.autoClear = false;
      renderer.render(veil, veilCamera);
      renderer.clearDepth();
      renderer.render(detail, camera);
      renderer.autoClear = true;
    }
  }

  function frame(aspect) {
    // The orthographic scale applies at every depth, even when orbiting.
    const span = distance * Math.max(1, 1.16 / aspect);
    camera.aspect = aspect;
    camera.top = span / 2;
    camera.bottom = -camera.top;
    camera.right = aspect * camera.top;
    camera.left = -camera.right;
    camera.updateProjectionMatrix();
    camera.position.setFromSphericalCoords(4, Math.PI / 2 - pitch, yaw).add(target);
    camera.lookAt(target);
    camera.updateMatrixWorld();
    return span;
  }

  function annotate(span) {
    const pixelsPerMm = height * anatomy.manifest.transform.scale / span;
    const mm = pixelsPerMm * 20 > width * .25 ? 10 : 20;
    ruler.style.width = mm * pixelsPerMm + 'px';
    ruler.textContent = mm + ' mm';
    const points = labels.map(({center}) => center.clone().project(camera));
    const overlap = Math.abs(points[0].x - points[1].x) * width / 2 < 36;
    labels.forEach(({node}, i) => {
      const x = (1 + points[i].x) * width / 2, y = (1 - points[i].y) * height / 2;
      node.hidden = view === 'surface' || overlap || x < 16 || x > width - 16 || y < (view === 'hippocampus' ? 87 : 58) || y > height - 12;
      node.style.left = x + 'px';
      node.style.top = y + 'px';
    });
  }

  function draw() {
    raf = 0;
    if (lost || disposed || !visible) return;
    const rect = stage.getBoundingClientRect();
    if (!rect.width || !rect.height) return;
    if (width !== rect.width || height !== rect.height) {
      width = rect.width;
      height = rect.height;
      renderer.setSize(width, height, false);
    }
    annotate(frame(width / height));
    renderFrame();
    root.dataset.frames = String(Number(root.dataset.frames || 0) + 1);
    root.dataset.yaw = yaw.toFixed(4);
    root.dataset.zoom = (baseDistance / distance).toFixed(3);
  }
  function request() {
    if (!initializing && !raf && !lost && !disposed && visible) raf = requestAnimationFrame(draw);
  }
  function setView(next) {
    if (!['surface', 'location', 'hippocampus'].includes(next)) return;
    view = next;
    root.dataset.view = view;
    target.copy(view === 'hippocampus' ? hipCenter : new T.Vector3());
    baseDistance = view === 'hippocampus' ? 1.03 : 2.22;
    distance = baseDistance;
    yaw = view === 'hippocampus' ? 0 : -.48;
    pitch = view === 'hippocampus' ? 1.02 : .68;
    opacity.value = '32';
    updateOpacity();
    root.querySelectorAll('[data-brain-view]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.brainView === view)));
    root.querySelectorAll('[data-brain-explanation]').forEach(node => { node.hidden = node.dataset.brainExplanation !== view; });
    renderer.shadowMap.needsUpdate = true;
    request();
  }
  function updateOpacity() {
    paper.opacity = 1 - opacity.valueAsNumber / 100;
    root.querySelector('[data-brain-percent]').textContent = opacity.value + '%';
    request();
  }
  listen(opacity, 'input', updateOpacity);
  function zoom(factor) { distance = clamp(distance * factor, baseDistance * .45, baseDistance * 1.9); request(); }
  const reset = () => setView('location');
  root.querySelectorAll('[data-brain-view]').forEach(button => listen(button, 'click', () => setView(button.dataset.brainView)));
  listen(root.querySelector('[data-brain-reset]'), 'click', reset);
  listen(root.querySelector('[data-brain-in]'), 'click', () => zoom(1 / 1.18));
  listen(root.querySelector('[data-brain-out]'), 'click', () => zoom(1.18));

  let drag = null;
  listen(canvas, 'pointerdown', event => {
    if (!['mouse', 'pen'].includes(event.pointerType) || event.button !== 0) return;
    drag = {x: event.clientX, y: event.clientY, yaw, pitch};
    canvas.setPointerCapture(event.pointerId);
    canvas.focus({preventScroll: true});
  });
  listen(canvas, 'pointermove', event => {
    if (!drag) return;
    yaw = drag.yaw - (event.clientX - drag.x) * .006;
    pitch = clamp(drag.pitch + (event.clientY - drag.y) * .005, -1.2, 1.2);
    request();
  });
  for (const event of ['pointerup', 'pointercancel', 'lostpointercapture']) listen(canvas, event, () => { drag = null; });
  let touch = null;
  listen(canvas, 'touchstart', event => {
    if (event.touches.length !== 1) { touch = null; return; }
    const point = event.touches[0];
    touch = {x: point.clientX, y: point.clientY, yaw, axis: null};
  }, {passive: true});
  listen(canvas, 'touchmove', event => {
    if (!touch || event.touches.length !== 1) return;
    const dx = event.touches[0].clientX - touch.x, dy = event.touches[0].clientY - touch.y;
    if (!touch.axis && Math.hypot(dx, dy) > 9) touch.axis = Math.abs(dx) > Math.abs(dy) * 1.2 ? 'x' : 'y';
    if (touch.axis === 'x') { event.preventDefault(); yaw = touch.yaw - dx * .008; request(); }
  }, {passive: false});
  for (const event of ['touchend', 'touchcancel']) listen(canvas, event, () => { touch = null; }, {passive: true});
  listen(canvas, 'keydown', event => {
    const actions = {ArrowLeft: () => { yaw -= .12; }, ArrowRight: () => { yaw += .12; }, ArrowUp: () => { pitch = clamp(pitch + .1, -1.2, 1.2); }, ArrowDown: () => { pitch = clamp(pitch - .1, -1.2, 1.2); }, '+': () => zoom(1 / 1.18), '=': () => zoom(1 / 1.18), '-': () => zoom(1.18), Home: reset};
    if (!actions[event.key]) return;
    event.preventDefault();
    actions[event.key]();
    request();
  });
  const resize = new ResizeObserver(request);
  resize.observe(stage);
  const observer = new IntersectionObserver(entries => {
    // A resize can move this stage out of view and back in a single batch.
    visible = entries.at(-1).isIntersecting && !document.hidden;
    if (visible) request();
    else { cancelAnimationFrame(raf); raf = 0; }
  });
  observer.observe(stage);
  listen(document, 'visibilitychange', () => {
    const rect = stage.getBoundingClientRect();
    visible = !document.hidden && rect.bottom > 0 && rect.top < innerHeight;
    if (visible) request();
    else { cancelAnimationFrame(raf); raf = 0; }
  });
  listen(canvas, 'webglcontextlost', event => {
    event.preventDefault(); lost = true;
    cancelAnimationFrame(raf); raf = 0;
    fallback();
  });
  listen(canvas, 'webglcontextrestored', () => {
    lost = false; reset(); renderer.shadowMap.needsUpdate = true;
    canvas.hidden = false; poster.hidden = true;
    root.dataset.brainState = 'ready'; setEnabled(true); request();
  });
  setView('location');
  initializing = false;
  // Draw behind the poster before revealing the canvas: no empty first frame.
  draw();
  canvas.hidden = false;
  poster.hidden = true;
  root.dataset.brainState = 'ready';
  setEnabled(true);
  return {renderer, camera, scene, setView, renderFrame, frame, draw: () => { visible = true; draw(); }, dispose() {
    disposed = true;
    cancelAnimationFrame(raf);
    listeners.abort(); resize.disconnect(); observer.disconnect();
    for (const mesh of anatomy.meshes) { mesh.geometry.dispose(); mesh.material.dispose(); }
    paper.dispose(); sheet.geometry.dispose();
    key.shadow.map?.dispose(); renderer.dispose(); fallback();
  }};
}
