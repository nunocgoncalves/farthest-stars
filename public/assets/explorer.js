// A photograph's page: the zoomable picture with its markers, the table of objects, the layer of checked stars,
// and the single-frame comparison. The page names its photograph with <body data-photo="…">; everything else comes
// from catalog.js, and the checked stars from stars/<slug>.json.
import { lines, locate, objects as O, photos } from './catalog.js';
import { degPerPixel, inFrame, toPicture, toSky } from './wcs.js';

const slug = document.body.dataset.photo, im = photos[slug], sol = im.solution, aspect = sol.w / sol.h;
const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;
const $ = (sel, el = document) => el.querySelector(sel);
const esc = text => String(text).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');

// Sky coordinates to the nearest minute.
const sexagesimal = (minutes, unit, minute) => `${Math.floor(minutes / 60)}${unit} ${String(minutes % 60).padStart(2, '0')}${minute}`;
const fmtRA = ra => sexagesimal(Math.round(ra * 4) % 1440, 'h', 'm'); // 4 minutes of time to a degree; 24h 00m is 0h 00m
const fmtDec = d => (d < 0 ? '−' : '+') + sexagesimal(Math.round(Math.abs(d) * 60), '°', '′');

// Where each marked object sits in the photograph, as fractions of its width and height.
const at = Object.fromEntries(Object.keys(im.spots).map(id => [id, locate(im, id)]));

// Objects nearest first; the Milky Way, which we are inside, leads. The table and Previous/Next share this order.
const order = Object.keys(im.spots).sort((a, b) => (O[a].dist ?? 0) - (O[b].dist ?? 0));

/* ---------- explorer ---------- */
const TICKS = 'M15 1v9M15 20v9M1 15h9M20 15h9';
const root = $('#explore');
root.innerHTML = `
  <div class="stage-wrap">
    <div class="stage" tabindex="0" aria-label="Photograph of the night sky. Drag to pan, scroll or pinch to zoom, arrow keys to move.">
      <div class="world">
        <img alt="${im.alt}" draggable="false">
        <svg class="lines" viewBox="0 0 100 100" preserveAspectRatio="none" aria-hidden="true"></svg>
        <div class="spots"></div>
      </div>
      <div class="hud hud-top">
        <button class="btn" id="t-labels" aria-pressed="true">Labels</button>
        <button class="btn" id="t-lines" aria-pressed="true">Lines</button>
        <button class="btn" id="t-stars" aria-pressed="false">Stars</button>
        <button class="btn tour" id="t-tour" aria-pressed="false">Tour</button>
      </div>
      <p class="hint">Drag to look around · click, then scroll to zoom · select a marker</p>
      <div class="hud hud-bottom">
        <div class="zoom">
          <button id="z-full" aria-label="Explore full screen" aria-pressed="false"></button>
          <button id="z-in" aria-label="Zoom in">+</button>
          <button id="z-out" aria-label="Zoom out">−</button>
          <button id="z-reset" aria-label="Reset view"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M13.5 8a5.5 5.5 0 1 1-1.6-3.9M12 1.8v2.6H9.4"/></svg></button>
        </div>
        <div class="readout">
          <span class="moon"><i></i><span>Full Moon<br>to scale</span></span>
          <span class="coord">RA <b id="ra">—</b><br>Dec <b id="dec">—</b></span>
        </div>
      </div>
    </div>
    <aside class="card" aria-live="polite" hidden>
      <div class="tour-bar"><i></i></div>
      <button class="card-close" aria-label="Close details">×</button>
      <div class="wrap"><div class="card-in"></div></div>
    </aside>
  </div>`;
const wrap = $('.stage-wrap', root), stage = $('.stage', root), world = $('.world', root), photo = $('.world > img', root);
const spotsEl = $('.spots', root), linesEl = $('.lines', root), hint = $('.hint', root);
const card = $('.card', root), cardIn = $('.card-in', root), prog = $('.tour-bar i', root);
const moon = $('.moon i', root), raEl = $('#ra'), decEl = $('#dec');
const tbody = $('#objects tbody');
let Wb = 0, Hb = 0, s = 1, tx = 0, ty = 0, minS = 1, coverS = 1, maxS = 8, selected = null, anim = null;

function layout() {
  const r = stage.getBoundingClientRect();
  if (r.width / r.height > aspect) { Hb = r.height; Wb = Hb * aspect; } else { Wb = r.width; Hb = Wb / aspect; }
  world.style.width = Wb + 'px'; world.style.height = Hb + 'px';
  minS = 1; coverS = Math.max(r.width / Wb, r.height / Hb);
  maxS = Math.max(6, (sol.w / Wb) * 1.4);
}
function clamp() {
  const r = stage.getBoundingClientRect();
  s = Math.min(maxS, Math.max(minS, s));
  const w = Wb * s, h = Hb * s;
  tx = w <= r.width ? (r.width - w) / 2 : Math.min(0, Math.max(r.width - w, tx));
  ty = h <= r.height ? (r.height - h) / 2 : Math.min(0, Math.max(r.height - h, ty));
}
function apply() {
  world.style.transform = `translate3d(${tx}px, ${ty}px, 0) scale(${s})`;
  world.style.setProperty('--inv', (1 / s).toFixed(4));
  const rel = s / coverS;
  spotsEl.querySelectorAll('.spot').forEach(d => d.classList.toggle('quiet', rel < (im.minz[d.dataset.id] || 0)));
  const px = 0.52 / degPerPixel(sol) * Wb / sol.w * s; // the Moon is about 0.52° wide
  moon.style.width = moon.style.height = Math.max(3, Math.min(60, px)) + 'px';
  drawStars();
}
function zoomAt(f, cx, cy) {
  const ns = Math.min(maxS, Math.max(minS, s * f)), k = ns / s;
  tx = cx - (cx - tx) * k; ty = cy - (cy - ty) * k; s = ns; clamp(); apply();
}
const home = () => { const r = stage.getBoundingClientRect(); return { s: coverS, tx: (r.width - Wb * coverS) / 2, ty: (r.height - Hb * coverS) / 2 }; };
function centerOn(fx, fy, S) {
  const r = stage.getBoundingClientRect(), ns = Math.min(maxS, Math.max(minS, S));
  // On a wide screen the details card covers the right of the photo, so centre in what is left of it.
  const offX = matchMedia('(min-width: 960px)').matches && !card.hidden ? -180 : 0;
  return { s: ns, tx: r.width / 2 + offX - fx * Wb * ns, ty: r.height / 2 - fy * Hb * ns };
}
function flyTo(target, ms = 1700) {
  cancelAnim();
  // A function target is aimed again on every frame, so a flight to an object still lands on it
  // when the stage changes size on the way (the window is resized, or the web fonts arrive and move the header).
  const aim = typeof target === 'function' ? target : null;
  const centre = (g, r) => ({ x: (r.width / 2 - g.tx) / (Wb * g.s), y: (r.height / 2 - g.ty) / (Hb * g.s), s: g.s });
  if (reduce) { const g = aim ? aim() : target; s = g.s; tx = g.tx; ty = g.ty; clamp(); apply(); return Promise.resolve(); }
  const r0 = stage.getBoundingClientRect();
  const c0 = centre({ s, tx, ty }, r0);
  let c1 = centre(aim ? aim() : target, r0);
  const dist = Math.hypot(c1.x - c0.x, c1.y - c0.y);
  const dip = Math.min(0.85, dist * 2.2);
  stage.setAttribute('aria-busy', 'true'); // until the flight lands or is interrupted
  return new Promise(res => {
    const t0 = performance.now();
    const step = now => {
      const r = stage.getBoundingClientRect();
      if (aim) c1 = centre(aim(), r);
      const t = Math.min(1, (now - t0) / ms), e = t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;
      const ls = Math.log(c0.s) * (1 - e) + Math.log(c1.s) * e - dip * Math.sin(Math.PI * e) * Math.log(Math.max(c0.s, c1.s, 1.5));
      s = Math.max(minS, Math.exp(ls));
      const cx = c0.x + (c1.x - c0.x) * e, cy = c0.y + (c1.y - c0.y) * e;
      tx = r.width / 2 - cx * Wb * s;
      ty = r.height / 2 - cy * Hb * s;
      clamp(); apply();
      if (t < 1) anim = requestAnimationFrame(step); else { anim = null; stage.removeAttribute('aria-busy'); res(); }
    };
    anim = requestAnimationFrame(step);
  });
}
function cancelAnim() { if (anim) cancelAnimationFrame(anim); anim = null; stage.removeAttribute('aria-busy'); }

function buildSpots() {
  spotsEl.innerHTML = '';
  for (const [id, [fx, fy]] of Object.entries(at)) {
    const o = O[id], d = document.createElement('div');
    d.className = 'spot' + (im.sides[id] ? ' ' + im.sides[id] : '');
    d.style.left = fx * 100 + '%'; d.style.top = fy * 100 + '%'; d.dataset.id = id;
    d.innerHTML = `<button type="button" aria-label="${o.name}"><svg viewBox="0 0 30 30" aria-hidden="true"><path class="under" d="${TICKS}"/><path class="over" d="${TICKS}"/></svg><span class="tag">${o.name}</span></button>`;
    $('button', d).addEventListener('click', e => { e.stopPropagation(); stopTour(); select(id, true); });
    spotsEl.appendChild(d);
  }
  // Constellation lines stop short of each star, as on an atlas, so they never cross a marker.
  // The line layer's units are percentages of each side, so the gap is measured in the photo's own proportions.
  const gap = 1.5;
  linesEl.innerHTML = lines.map(([a, b]) => {
    const p = locate(im, a), q = locate(im, b);
    if (!inFrame(p) || !inFrame(q)) return '';
    const dx = (q[0] - p[0]) * 100 * aspect, dy = (q[1] - p[1]) * 100, len = Math.hypot(dx, dy);
    if (len <= gap * 2.5) return '';
    const ux = dx / len * gap / aspect, uy = dy / len * gap;
    return `<line x1="${p[0] * 100 + ux}" y1="${p[1] * 100 + uy}" x2="${q[0] * 100 - ux}" y2="${q[1] * 100 - uy}"/>`;
  }).join('');
}

function renderCard(id) {
  const o = O[id], i = order.indexOf(id);
  const elsewhere = Object.entries(photos).filter(([k, p]) => k !== slug && id in p.spots);
  cardIn.innerHTML = `
    <p class="kind">${o.kind}</p>
    <h2>${o.name}</h2>
    <dl class="spec">
      <div><dt>Distance</dt><dd>${o.distLabel}</dd></div>
      ${o.ra == null ? '' : `<div><dt>Position</dt><dd>RA ${fmtRA(o.ra)} · Dec ${fmtDec(o.dec)}</dd></div>`}
    </dl>
    <p class="fact">${o.fact}</p>
    <div class="nav">
      <button class="btn" data-go="${order[(i - 1 + order.length) % order.length]}">← Previous</button>
      <button class="btn" data-go="${order[(i + 1) % order.length]}">Next →</button>
      ${elsewhere.map(([k, p]) => `<a class="btn" href="/${k}/#${id}">See it at ${p.focal}</a>`).join('')}
      <button class="btn" data-share>${canShare ? 'Share' : 'Copy link'}</button>
    </div>`;
  $('[data-share]', cardIn).addEventListener('click', e => shareLink(e.currentTarget, o));
  cardIn.querySelectorAll('[data-go]').forEach(b => b.addEventListener('click', () => { stopTour(); select(b.dataset.go, true); }));
}
function select(id, fly) {
  selected = id; picked = null; drawStars();
  spotsEl.querySelectorAll('.spot').forEach(d => d.classList.toggle('on', d.dataset.id === id));
  tbody.querySelectorAll('tr').forEach(tr => tr.classList.toggle('on', tr.dataset.id === id));
  card.hidden = !id;
  writeHash();
  if (!id) { cardIn.innerHTML = ''; return Promise.resolve(); }
  renderCard(id); hint.classList.add('gone'); // the card can cover the hint, and the reader has found the markers

  const [fx, fy] = at[id];
  return fly ? flyTo(() => centerOn(fx, fy, Math.min(im.spots[id], maxS))) : Promise.resolve();
}

/* links: #m31 opens that object. Any other anchor, such as #objects, is left alone. */
function readHash() { // an object id, null for no object, undefined when the hash is not ours
  let raw; try { raw = decodeURIComponent(location.hash.slice(1)); } catch (e) { return undefined; }
  if (!raw) return null;
  return raw in im.spots ? raw : undefined;
}
let linked = ''; // the object the address shows now
function writeHash() {
  if (touring) return; // the tour would rewrite the address every few seconds
  const h = selected || '';
  if (h === linked) return;
  linked = h; history.replaceState(null, '', h ? '#' + h : location.pathname + location.search);
}
const canShare = !!navigator.share && matchMedia('(pointer: coarse)').matches;
async function shareLink(btn, o) {
  const url = location.origin + location.pathname + '#' + o.id;
  if (canShare) { try { await navigator.share({ title: `${o.name} · ${im.title}`, url }); } catch (e) { /* share sheet dismissed */ } return; }
  try { await navigator.clipboard.writeText(url); btn.textContent = 'Link copied'; }
  catch (e) { btn.textContent = 'Copy it from the address bar'; }
  setTimeout(() => { if (btn.isConnected) btn.textContent = 'Copy link'; }, 1800);
}
const toStage = smooth => root.scrollIntoView({ behavior: smooth && !reduce ? 'smooth' : 'auto', block: 'start' });
// Open an object from elsewhere on the page (the table), bringing the photograph back on screen first.
function go(id) {
  stopTour();
  const r = stage.getBoundingClientRect();
  if (r.top < -40 || r.bottom > innerHeight + 40) toStage(true);
  select(id, true);
}

/* pointer: drag, pinch, wheel */
const pts = new Map(); let pinch0 = null, engaged = false;
const hideHint = () => hint.classList.add('gone');
stage.addEventListener('pointerdown', e => {
  if (e.target.closest('button')) return;
  engaged = true; stage.setPointerCapture(e.pointerId); pts.set(e.pointerId, { x: e.clientX, y: e.clientY });
  cancelAnim(); stopTour(); hideHint();
  if (pts.size === 1) stage.classList.add('dragging');
  if (pts.size === 2) { const [a, b] = [...pts.values()]; pinch0 = { d: Math.hypot(a.x - b.x, a.y - b.y), s }; }
});
stage.addEventListener('pointermove', e => {
  const r = stage.getBoundingClientRect();
  const fx = (e.clientX - r.left - tx) / (Wb * s), fy = (e.clientY - r.top - ty) / (Hb * s);
  if (fx >= 0 && fx <= 1 && fy >= 0 && fy <= 1) { const [ra, dec] = toSky(sol, fx, fy); raEl.textContent = fmtRA(ra); decEl.textContent = fmtDec(dec); }
  if (!pts.has(e.pointerId)) return;
  const p = pts.get(e.pointerId), dx = e.clientX - p.x, dy = e.clientY - p.y;
  pts.set(e.pointerId, { x: e.clientX, y: e.clientY });
  if (pts.size === 1) { tx += dx; ty += dy; clamp(); apply(); }
  else if (pts.size === 2 && pinch0) {
    const [a, b] = [...pts.values()], d = Math.hypot(a.x - b.x, a.y - b.y);
    zoomAt((pinch0.s * d / pinch0.d) / s, (a.x + b.x) / 2 - r.left, (a.y + b.y) / 2 - r.top);
  }
});
const up = e => { pts.delete(e.pointerId); if (pts.size < 2) pinch0 = null; if (!pts.size) stage.classList.remove('dragging'); };
stage.addEventListener('pointerup', up); stage.addEventListener('pointercancel', up);
stage.addEventListener('pointerenter', () => { engaged = false; });
stage.addEventListener('pointerleave', () => { engaged = false; });
stage.addEventListener('focus', () => { engaged = true; });
stage.addEventListener('wheel', e => {
  // Scrolling the page must not get stuck on the photo, so the wheel zooms only after a click on it.
  if (!engaged && !e.ctrlKey) { hint.textContent = 'Click the photo first, then scroll to zoom'; hint.classList.remove('gone'); clearTimeout(hint._t); hint._t = setTimeout(hideHint, 1600); return; }
  e.preventDefault(); cancelAnim(); stopTour(); hideHint();
  const r = stage.getBoundingClientRect();
  zoomAt(Math.exp(-e.deltaY * (e.deltaMode === 1 ? 0.05 : 0.0018)), e.clientX - r.left, e.clientY - r.top);
}, { passive: false });
stage.addEventListener('dblclick', e => {
  if (e.target.closest('button')) return;
  const r = stage.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top, ns = Math.min(maxS, s * 2.2), k = ns / s;
  flyTo({ s: ns, tx: x - (x - tx) * k, ty: y - (y - ty) * k }, 600);
});
stage.addEventListener('keydown', e => {
  const r = stage.getBoundingClientRect(), step = 80;
  const map = { ArrowLeft: [step, 0], ArrowRight: [-step, 0], ArrowUp: [0, step], ArrowDown: [0, -step] };
  if (map[e.key]) { e.preventDefault(); stopTour(); tx += map[e.key][0]; ty += map[e.key][1]; clamp(); apply(); }
  else if (e.key === '+' || e.key === '=') zoomAt(1.4, r.width / 2, r.height / 2);
  else if (e.key === '-' || e.key === '_') zoomAt(1 / 1.4, r.width / 2, r.height / 2);
  else if (e.key === 'Escape') { stopTour(); select(null); }
});
const zc = f => { const r = stage.getBoundingClientRect(), ns = Math.min(maxS, Math.max(minS, s * f)), k = ns / s; flyTo({ s: ns, tx: r.width / 2 - (r.width / 2 - tx) * k, ty: r.height / 2 - (r.height / 2 - ty) * k }, 450); };
$('#z-in').onclick = () => { stopTour(); zc(1.8); };
$('#z-out').onclick = () => { stopTour(); zc(1 / 1.8); };
$('#z-reset').onclick = () => { stopTour(); flyTo(home(), 900); };
const fullBtn = $('#z-full');
const fullIcon = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M2 6V2h4M14 6V2h-4M2 10v4h4M14 10v4h-4"/></svg>';
const doneIcon = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4 4l8 8M12 4l-8 8"/></svg>';
function setFull(on) {
  wrap.classList.toggle('full', on); fullBtn.setAttribute('aria-pressed', String(on));
  fullBtn.setAttribute('aria-label', on ? 'Close full screen' : 'Explore full screen'); fullBtn.innerHTML = on ? doneIcon : fullIcon;
  document.documentElement.style.overflow = on ? 'hidden' : ''; document.body.style.overflow = on ? 'hidden' : '';
  if (!on) toStage(false);
}
fullBtn.innerHTML = fullIcon;
fullBtn.onclick = () => setFull(!wrap.classList.contains('full'));
addEventListener('keydown', e => { if (e.key === 'Escape' && wrap.classList.contains('full')) setFull(false); });
$('.card-close', root).onclick = () => { stopTour(); select(null); };
const toggle = (btn, cls) => { btn.onclick = () => { const on = btn.getAttribute('aria-pressed') !== 'true'; btn.setAttribute('aria-pressed', on); stage.classList.toggle(cls, !on); }; };
toggle($('#t-labels'), 'no-labels'); toggle($('#t-lines'), 'no-lines');

/* ---------- every checked star ---------- */
// Off until asked for, and fetched on first use. Each star is placed from its sky position with this photograph's plate
// solution, the same way as a marker, so stars and markers cannot disagree. analysis/ measured every one in the picture.
const starsBtn = $('#t-stars'), dots = document.createElement('canvas'), ctx = dots.getContext('2d');
dots.className = 'dots'; dots.hidden = true; dots.setAttribute('aria-hidden', 'true');
stage.insertBefore(dots, $('.hud-top', root));
let field = null, fieldAt = null, mags = null, picked = null, downAt = null;
const STAR_COLOURS = [[0, '#a9c3ff'], [0.3, '#dbe5ff'], [0.6, '#fff6e6'], [1.0, '#ffdca6'], [1.4, '#ffbf80'], [9, '#ff9f6b']]; // by B−V, blue to red
async function loadStars() {
  if (field) return;
  const res = await fetch(`/assets/stars/${slug}.json`);
  if (!res.ok) throw new Error(`${res.status} ${res.url}`);
  field = await res.json();
  field.c = Object.fromEntries(field.cols.map((name, i) => [name, i]));
  fieldAt = field.rows.map(r => toPicture(sol, r[field.c.ra], r[field.c.dec]));
  mags = field.rows.map(r => r[field.c.v]).sort((a, b) => a - b);
}
const starsOn = () => !dots.hidden && !!fieldAt;
// The faintest star drawn: about one star for every 2,000 square pixels of screen in the opening view, and more as the view
// zooms in, so the photo stays visible under them. Every star shows from about three times the opening zoom.
function starLimit() {
  const r = stage.getBoundingClientRect(), k = Math.round(r.width * r.height / 2000 * (s / coverS) ** 2);
  return k >= mags.length ? Infinity : mags[k];
}
function drawStars() {
  if (!starsOn()) return;
  const r = stage.getBoundingClientRect(), dpr = Math.min(2, devicePixelRatio || 1), w = Math.round(r.width * dpr), h = Math.round(r.height * dpr);
  if (dots.width !== w || dots.height !== h) { dots.width = w; dots.height = h; }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, r.width, r.height);
  const grow = Math.min(1.8, Math.max(1, Math.sqrt(s / coverS))), paths = STAR_COLOURS.map(() => new Path2D()), { v, bv } = field.c, lim = starLimit();
  fieldAt.forEach(([fx, fy], i) => {
    const x = tx + fx * Wb * s, y = ty + fy * Hb * s, row = field.rows[i];
    if (row[v] > lim || x < -8 || y < -8 || x > r.width + 8 || y > r.height + 8) return;
    const rad = Math.max(2.2, Math.min(6, 6.5 - 0.5 * row[v])) * grow;
    const k = STAR_COLOURS.findIndex(([edge]) => (row[bv] ?? 0.6) < edge);
    paths[k].moveTo(x + rad, y); paths[k].arc(x, y, rad, 0, 2 * Math.PI);
  });
  ctx.lineWidth = 2.6; ctx.strokeStyle = 'rgba(0, 0, 0, 0.55)'; paths.forEach(p => ctx.stroke(p));
  ctx.lineWidth = 1.1; paths.forEach((p, k) => { ctx.strokeStyle = STAR_COLOURS[k][1]; ctx.stroke(p); });
  if (picked != null) {
    const [fx, fy] = fieldAt[picked], x = tx + fx * Wb * s, y = ty + fy * Hb * s;
    ctx.lineWidth = 2; ctx.strokeStyle = getComputedStyle(document.documentElement).getPropertyValue('--red'); ctx.beginPath(); ctx.arc(x, y, 9, 0, 2 * Math.PI); ctx.stroke();
  }
}
function flash(text, ms = 2600) { hint.textContent = text; hint.classList.remove('gone'); clearTimeout(hint._t); hint._t = setTimeout(hideHint, ms); }
starsBtn.onclick = async () => {
  const on = starsBtn.getAttribute('aria-pressed') !== 'true';
  starsBtn.setAttribute('aria-pressed', String(on));
  if (!on) { dots.hidden = true; if (picked != null) select(null); return; }
  try { await loadStars(); } catch (e) { starsBtn.setAttribute('aria-pressed', 'false'); flash('The stars could not be loaded'); return; }
  if (starsBtn.getAttribute('aria-pressed') !== 'true') return; // turned off again while loading
  dots.hidden = false; drawStars();
  flash(`${field.rows.length.toLocaleString('en-US')} checked stars · zoom in for fainter ones`);
};
// A tap on the photo, not a drag, picks the nearest checked star within reach of the finger or pointer.
stage.addEventListener('pointerdown', e => { downAt = { x: e.clientX, y: e.clientY }; });
stage.addEventListener('click', e => {
  if (!starsOn() || e.target.closest('button') || !downAt || Math.hypot(e.clientX - downAt.x, e.clientY - downAt.y) > 6) return;
  const r = stage.getBoundingClientRect(), px = e.clientX - r.left, py = e.clientY - r.top;
  let best = -1, bestD = matchMedia('(pointer: coarse)').matches ? 22 : 14;
  const lim = starLimit(), { v } = field.c;
  fieldAt.forEach(([fx, fy], i) => {
    const d = Math.hypot(tx + fx * Wb * s - px, ty + fy * Hb * s - py);
    if (d < bestD && field.rows[i][v] <= lim) { bestD = d; best = i; }
  });
  if (best >= 0) showStar(best);
});
function distanceText(row) {
  const d = row[field.c.dist_ly], src = { G: 'Gaia', H: 'Hipparcos' }[row[field.c.dist_src]];
  if (d == null) return 'Not well measured';
  const shown = d >= 100 ? Math.round(d).toLocaleString('en-US') : d.toFixed(1);
  return `${d >= 1000 ? '~' : ''}${shown} light-years${src ? ` <span class="dim">(${src} parallax)</span>` : ''}`;
}
function showStar(i) {
  stopTour(); select(null);
  const row = field.rows[i], c = field.c, info = field.researched[i];
  const name = info ? info.name : row[c.name];
  const kind = (info ? info.kind : [row[c.designation], field.kinds[row[c.kind]]].filter(Boolean).join(' · ')).replace(`${name} · `, ''); // the name once, not twice
  const site = (u => { try { return new URL(u).hostname.replace(/^www\./, ''); } catch (e) { return u; } });
  cardIn.innerHTML = `
    <p class="kind">${esc(kind)}</p>
    <h2>${esc(name)}</h2>
    <dl class="spec">
      <div><dt>Distance</dt><dd>${info ? esc(info.distLabel) : distanceText(row)}</dd></div>
      <div><dt>Brightness</dt><dd>Magnitude ${row[c.v].toFixed(1)}${row[c.spectral_type] ? ` · ${esc(row[c.spectral_type])}` : ''}</dd></div>
      <div><dt>Position</dt><dd>RA ${fmtRA(row[c.ra])} · Dec ${fmtDec(row[c.dec])}</dd></div>
      ${info ? info.facts.map(([k, v]) => `<div><dt>${esc(k)}</dt><dd>${esc(v)}</dd></div>`).join('') : ''}
      <div><dt>Checked</dt><dd>Found ${row[c.offset_px].toFixed(1)} px from its catalogue position, ${row[c.snr]} times brighter than the noise, with the brightness and colour the catalogue gives it</dd></div>
    </dl>
    ${info?.fact ? `<p class="fact">${esc(info.fact)}</p>` : ''}${info?.left ? `<p class="fact">${esc(info.left)}</p>` : ''}
    ${info?.sources?.length ? `<p class="sources">Sources: ${info.sources.map(u => `<a href="${esc(u)}" target="_blank" rel="noopener">${esc(site(u))}</a>`).join(', ')}</p>` : ''}`;
  card.hidden = false; hint.classList.add('gone'); picked = i; drawStars();
}

/* tour */
let touring = false, tourRaf = null;
const tourBtn = $('#t-tour');
tourBtn.onclick = () => touring ? stopTour() : startTour();
async function startTour() {
  touring = true; tourBtn.setAttribute('aria-pressed', 'true'); tourBtn.textContent = 'Stop tour'; hideHint();
  await flyTo(home(), 900);
  for (let i = 0; i < im.tour.length && touring; i++) {
    await select(im.tour[i], true);
    if (!touring) break;
    await hold(7000);
  }
  if (touring) { stopTour(); select(null); flyTo(home(), 1400); }
}
function hold(ms) {
  return new Promise(res => {
    const t0 = performance.now();
    const tick = now => { if (!touring) { prog.style.width = '0'; return res(); } const t = Math.min(1, (now - t0) / ms); prog.style.width = t * 100 + '%'; if (t < 1) tourRaf = requestAnimationFrame(tick); else { prog.style.width = '0'; res(); } };
    tourRaf = requestAnimationFrame(tick);
  });
}
function stopTour() {
  if (!touring) return; touring = false; cancelAnimationFrame(tourRaf); prog.style.width = '0';
  tourBtn.setAttribute('aria-pressed', 'false'); tourBtn.textContent = 'Tour';
  writeHash();
}

/* ---------- objects table ---------- */
tbody.innerHTML = order.map(id => {
  const o = O[id], k = o.kind.split(' · '), [ra, dec] = o.ra == null ? ['', ''] : [fmtRA(o.ra), fmtDec(o.dec)];
  return `<tr data-id="${id}"><th scope="row"><a href="#${id}">${o.name}</a></th><td class="wide">${k.length > 1 ? k[0] : ''}</td><td>${k[k.length - 1]}</td>` +
    `<td class="num">${o.distLabel.replace('light-years', 'ly')}</td><td class="num wide">${ra}</td><td class="num wide">${dec}</td></tr>`;
}).join('');
tbody.addEventListener('click', e => { const a = e.target.closest('a'); if (!a) return; e.preventDefault(); go(a.closest('tr').dataset.id); });

/* ---------- start ---------- */
const hiRes = new Image();
photo.src = im.sm; // the small version first, the full one when it has loaded
hiRes.onload = () => { photo.src = im.src; };
hiRes.src = im.src;
layout(); buildSpots();
({ s, tx, ty } = home()); clamp(); apply();
new ResizeObserver(() => {
  const r = stage.getBoundingClientRect(), cx = (r.width / 2 - tx) / (Wb * s), cy = (r.height / 2 - ty) / (Hb * s), rel = s / coverS;
  layout(); s = coverS * rel; tx = r.width / 2 - cx * Wb * s; ty = r.height / 2 - cy * Hb * s; clamp(); apply();
}).observe(stage);
const start = readHash();
if (start) {
  linked = start; select(start, true);
  if (stage.getBoundingClientRect().bottom > innerHeight) { // a linked object should open on screen
    toStage(false);
    // The header changes height when the web fonts arrive; line up again unless the reader has moved on.
    document.fonts.ready.then(() => { if (Math.abs(stage.getBoundingClientRect().top) < 80) toStage(false); });
  }
}
addEventListener('hashchange', () => {
  const at = readHash();
  if (at === undefined) return;
  linked = at || '';
  if (at === selected) return;
  if (at) go(at); else { stopTour(); select(null); }
});

/* ---------- one frame against the stack ---------- */
const cmp = $('#compare'), range = $('#cmp-range');
const setPos = x => { const r = cmp.getBoundingClientRect(), v = Math.max(0, Math.min(100, (x - r.left) / r.width * 100)); range.value = v; cmp.style.setProperty('--pos', v + '%'); };
range.addEventListener('input', () => cmp.style.setProperty('--pos', range.value + '%'));
let cmpDown = false;
cmp.addEventListener('pointerdown', e => { cmpDown = true; if (e.pointerType === 'mouse') setPos(e.clientX); });
cmp.addEventListener('pointermove', e => { if (cmpDown || e.pointerType === 'mouse' && e.buttons) setPos(e.clientX); });
['pointerup', 'pointercancel', 'pointerleave'].forEach(t => cmp.addEventListener(t, () => { cmpDown = false; }));
cmp.addEventListener('click', e => setPos(e.clientX));
// The two pictures are about 1.7 MB and far down the page, so they are fetched only when the reader gets near.
const cmpNear = new IntersectionObserver(es => {
  if (!es.some(e => e.isIntersecting)) return;
  cmpNear.disconnect(); $('#cmp-after').src = im.cmp; $('#cmp-before').src = im.single;
}, { rootMargin: '400px 0px' });
cmpNear.observe(cmp);
