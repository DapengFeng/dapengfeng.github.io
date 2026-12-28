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
    const material = new T.MeshStandardMaterial({color: hip ? '#bc803c' : '#c6b3a2', roughness: hip ? .5 : .61, metalness: 0});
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
  const controls = [...root.querySelectorAll('button')];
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
  renderer.setClearColor('#eeeade', 0);
  renderer.shadowMap.enabled = true;
  renderer.shadowMap.type = T.PCFSoftShadowMap;
  renderer.shadowMap.autoUpdate = false;
  const scene = new T.Scene(), camera = new T.PerspectiveCamera(30, 1, .01, 40);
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

  // Draw just the projected silhouette of the hidden hemisphere. A separate
  // opaque mask avoids the accumulation of dozens of translucent cortical pieces.
  const maskScene = new T.Scene(), maskMaterial = new T.MeshBasicMaterial({color: 0xffffff});
  const leftCortex = anatomy.meshes.find(mesh => mesh.name === 'left-cortex');
  maskScene.add(new T.Mesh(leftCortex.geometry, maskMaterial));
  const maskTarget = new T.WebGLRenderTarget(1, 1, {minFilter: T.LinearFilter, magFilter: T.LinearFilter});
  const contourMaterial = new T.ShaderMaterial({
    uniforms: {mask: {value: maskTarget.texture}, texel: {value: new T.Vector2(1, 1)}, tint: {value: new T.Color('#7c8b7b')}},
    vertexShader: 'varying vec2 vUv; void main(){ vUv = uv; gl_Position = vec4(position.xy, 0.0, 1.0); }',
    fragmentShader: `uniform sampler2D mask; uniform vec2 texel; uniform vec3 tint; varying vec2 vUv;
      void main(){
        float a = texture2D(mask, vUv).a;
        float nearby = (texture2D(mask, vUv + vec2(texel.x, 0.0)).a + texture2D(mask, vUv - vec2(texel.x, 0.0)).a + texture2D(mask, vUv + vec2(0.0, texel.y)).a + texture2D(mask, vUv - vec2(0.0, texel.y)).a) * 0.25;
        gl_FragColor = vec4(tint, abs(a - nearby) * 0.5 + a * 0.012);
        #include <colorspace_fragment>
      }`,
    transparent: true, depthWrite: false, depthTest: false, toneMapped: false
  });
  const overlay = new T.Scene(), overlayGeometry = new T.PlaneGeometry(2, 2);
  overlay.add(new T.Mesh(overlayGeometry, contourMaterial));
  const overlayCamera = new T.OrthographicCamera(-1, 1, 1, -1, 0, 1);
  const clearColor = new T.Color(), bufferSize = new T.Vector2();

  const hipMeshes = anatomy.meshes.filter(mesh => mesh.userData.hippocampus);
  const hipBox = new T.Box3();
  hipMeshes.forEach(mesh => hipBox.union(mesh.geometry.boundingBox));
  const hipCenter = hipBox.getCenter(new T.Vector3());
  const hipSize = hipBox.getSize(new T.Vector3()).length();
  const target = new T.Vector3();
  let view = 'location', yaw = -.88, pitch = .28, distance = 4, baseDistance = 4;
  let raf = 0, visible = true, lost = false, disposed = false, initializing = true, width = 0, height = 0;
  const clamp = T.MathUtils.clamp;
  const listeners = new AbortController();
  const listen = (node, type, callback, options = {}) => node.addEventListener(type, callback, {...options, signal: listeners.signal});

  function renderFrame() {
    if (view === 'location') {
      renderer.getDrawingBufferSize(bufferSize);
      if (maskTarget.width !== bufferSize.x || maskTarget.height !== bufferSize.y) maskTarget.setSize(bufferSize.x, bufferSize.y);
      contourMaterial.uniforms.texel.value.set(1.4 / bufferSize.x, 1.4 / bufferSize.y);
      renderer.getClearColor(clearColor);
      const clearAlpha = renderer.getClearAlpha();
      renderer.setRenderTarget(maskTarget);
      renderer.setClearColor(0x000000, 0);
      renderer.render(maskScene, camera);
      renderer.setRenderTarget(null);
      renderer.setClearColor(clearColor, clearAlpha);
      renderer.render(scene, camera);
      renderer.autoClear = false;
      renderer.render(overlay, overlayCamera);
      renderer.autoClear = true;
    } else renderer.render(scene, camera);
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
      camera.aspect = width / height;
      camera.updateProjectionMatrix();
    }
    const framing = camera.aspect < 1.15 ? 1.15 / camera.aspect : 1;
    camera.position.set(target.x + distance * framing * Math.sin(yaw) * Math.cos(pitch), target.y + distance * framing * Math.sin(pitch), target.z + distance * framing * Math.cos(yaw) * Math.cos(pitch));
    camera.lookAt(target);
    camera.updateMatrixWorld();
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
    for (const mesh of anatomy.meshes) {
      const hip = mesh.userData.hippocampus;
      // Hide the near hemisphere's surface; the silhouette pass preserves its
      // outline in the correct position while keeping the hippocampi unobscured.
      mesh.visible = (view !== 'hippocampus' || hip) && !(view === 'location' && mesh.name === 'left-cortex');
    }
    target.copy(view === 'hippocampus' ? hipCenter : new T.Vector3());
    baseDistance = view === 'hippocampus' ? Math.max(1.7, hipSize * 1.8) : 4;
    distance = baseDistance;
    yaw = view === 'surface' ? -.94 : view === 'location' ? -1.16 : -.04;
    pitch = view === 'hippocampus' ? 1.05 : .25;
    root.querySelectorAll('[data-brain-view]').forEach(button => button.setAttribute('aria-pressed', String(button.dataset.brainView === view)));
    root.querySelectorAll('[data-brain-explanation]').forEach(node => { node.hidden = node.dataset.brainExplanation !== view; });
    renderer.shadowMap.needsUpdate = true;
    request();
  }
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
  return {renderer, camera, scene, setView, renderFrame, draw: () => { visible = true; draw(); }, dispose() {
    disposed = true;
    cancelAnimationFrame(raf);
    listeners.abort(); resize.disconnect(); observer.disconnect();
    for (const mesh of anatomy.meshes) { mesh.geometry.dispose(); mesh.material.dispose(); }
    maskTarget.dispose(); maskMaterial.dispose(); contourMaterial.dispose(); overlayGeometry.dispose();
    key.shadow.map?.dispose(); renderer.dispose(); fallback();
  }};
}
