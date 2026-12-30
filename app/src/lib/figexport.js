// Figure export: the plot's SVG with its computed styles inlined, saved as SVG, as PNG (rendered at 3x on a canvas)
// or as PDF (vector, via svg2pdf.js, loaded only when a PDF is asked for, with Source Sans 3 embedded).
// - Exports always use the light theme, whatever the screen shows (dark-mode figures do not suit papers).
// - SVG and PNG embed Source Sans 3 (400 and 600, latin) as base64 @font-face, so they match the screen.
// - Only properties that differ from the inherited or initial value are written, to keep the files small.
// - The page is sized to the drawing's bounding box, so labels drawn past the plot edge are not cropped.
import font400 from '@fontsource/source-sans-3/files/source-sans-3-latin-400-normal.woff2?url';
import font600 from '@fontsource/source-sans-3/files/source-sans-3-latin-600-normal.woff2?url';

const PROPS = ['fill', 'fill-opacity', 'stroke', 'stroke-width', 'stroke-opacity', 'stroke-dasharray', 'stroke-linecap', 'stroke-linejoin',
  'opacity', 'font-size', 'font-weight', 'text-anchor', 'dominant-baseline', 'visibility', 'display'];
const INHERITED = new Set(['fill', 'fill-opacity', 'stroke', 'stroke-width', 'stroke-opacity', 'stroke-dasharray', 'stroke-linecap', 'stroke-linejoin',
  'font-size', 'font-weight', 'text-anchor', 'dominant-baseline', 'visibility']);
const INITIAL = { opacity: '1', display: 'inline', visibility: 'visible', 'fill-opacity': '1', 'stroke-opacity': '1', 'stroke-dasharray': 'none',
  'stroke-linecap': 'butt', 'stroke-linejoin': 'miter', 'dominant-baseline': 'auto', 'text-anchor': 'start', 'stroke-width': '1px', stroke: 'none' };
const FONT = "'Source Sans 3', 'Source Sans Pro', 'Helvetica Neue', Helvetica, Arial, 'Liberation Sans', 'DejaVu Sans', sans-serif";
const NS = 'http://www.w3.org/2000/svg';

const b64 = async url => { const buf = new Uint8Array(await (await fetch(url)).arrayBuffer()); let s = ''; for (let i = 0; i < buf.length; i += 0x8000) s += String.fromCharCode(...buf.subarray(i, i + 0x8000)); return btoa(s); };
let fontCss = null;
async function embeddedFonts() {
  if (fontCss != null) return fontCss;
  try {
    const [a, b] = await Promise.all([b64(font400), b64(font600)]);
    fontCss = `@font-face{font-family:'Source Sans 3';font-weight:400;src:url(data:font/woff2;base64,${a}) format('woff2')}@font-face{font-family:'Source Sans 3';font-weight:600;src:url(data:font/woff2;base64,${b}) format('woff2')}`;
  } catch { fontCss = ''; }
  return fontCss;
}

/** Run f with the page in the light theme (restored afterwards), so computed colours are the light ones. */
function inLight(f) {
  const html = document.documentElement, prev = html.getAttribute('data-theme');
  if (prev === 'light') return f();
  html.setAttribute('data-theme', 'light');
  try { return f(); } finally { if (prev == null) html.removeAttribute('data-theme'); else html.setAttribute('data-theme', prev); }
}
const weight = v => (parseInt(v, 10) || 400) >= 600 ? 'bold' : 'normal';

/** A standalone copy of an <svg> element: computed light-theme styles inlined, background added, sized to fit. */
export function standaloneSvg(svg, { background = true } = {}) {
  return inLight(() => {
    const box = svg.getBoundingClientRect();
    const w = Math.round(+svg.getAttribute('width') || box.width), h = Math.round(+svg.getAttribute('height') || box.height);
    const clone = svg.cloneNode(true);
    const src = [svg, ...svg.querySelectorAll('*')], dst = [clone, ...clone.querySelectorAll('*')];
    const computed = new Map(src.map(el => [el, getComputedStyle(el)]));
    const val = (cs, p) => { const v = cs.getPropertyValue(p); return p === 'font-weight' ? weight(v) : v; };
    src.forEach((el, i) => {
      const cs = computed.get(el), parent = el === svg ? null : computed.get(el.parentElement), d = dst[i];
      for (const a of PROPS) d.removeAttribute(a);
      for (const p of PROPS) {
        const v = val(cs, p);
        if (!v || v === 'normal' && p !== 'font-weight') continue;
        if (INHERITED.has(p) && parent ? v === val(parent, p) : INITIAL[p] === v) continue;   // unchanged from parent / initial
        if (p === 'display' && (v === 'block' || v === 'inline')) continue;
        if (p === 'font-weight' && v === 'normal' && !parent) continue;
        d.setAttribute(p, v);
      }
      if (el.classList?.contains('hover-only')) d.setAttribute('display', 'none');
      d.removeAttribute('class'); d.removeAttribute('style');
      for (const a of [...d.attributes]) if (a.name.startsWith('data-') || a.name.startsWith('on') || a.name === 'tabindex' || a.name.startsWith('aria-') || a.name === 'role') d.removeAttribute(a.name);
    });
    clone.querySelectorAll('title').forEach(t => t.remove());
    clone.setAttribute('xmlns', NS);
    clone.setAttribute('font-family', FONT);
    // fit the drawing: union of the nominal box and everything drawn (labels may sit past the edge)
    const host = document.createElement('div'); host.style.cssText = 'position:fixed;left:-10000px;top:0;visibility:hidden;';
    host.appendChild(clone); document.body.appendChild(host);
    let x0 = 0, y0 = 0, x1 = w, y1 = h;
    try { const b = clone.getBBox(); x0 = Math.min(0, Math.floor(b.x) - 4); y0 = Math.min(0, Math.floor(b.y) - 4); x1 = Math.max(w, Math.ceil(b.x + b.width) + 4); y1 = Math.max(h, Math.ceil(b.y + b.height) + 4); } catch {}
    host.remove();
    const W = x1 - x0, H = y1 - y0;
    clone.setAttribute('width', W); clone.setAttribute('height', H); clone.setAttribute('viewBox', `${x0} ${y0} ${W} ${H}`);
    clone.removeAttribute('visibility');
    if (background) {
      const r = document.createElementNS(NS, 'rect');
      r.setAttribute('x', x0); r.setAttribute('y', y0); r.setAttribute('width', W); r.setAttribute('height', H); r.setAttribute('fill', '#ffffff');
      clone.insertBefore(r, clone.firstChild);
    }
    return { clone, w: W, h: H };
  });
}

const slug = s => (s || 'figure').toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '').slice(0, 90) || 'figure';
function save(blob, name) {
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
async function withFonts(clone) {
  const css = await embeddedFonts();
  if (css) { const st = document.createElementNS(NS, 'style'); st.textContent = css; clone.insertBefore(st, clone.firstChild); }
  return clone;
}

export async function svgText(svg) {
  const { clone } = standaloneSvg(svg);
  await withFonts(clone);
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(clone);
}
export async function downloadSvg(svg, name) { save(new Blob([await svgText(svg)], { type: 'image/svg+xml' }), `${slug(name)}.svg`); }

export async function pngBlob(svg, scale = 3) {
  const { clone, w, h } = standaloneSvg(svg);
  await withFonts(clone);
  const url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(clone)], { type: 'image/svg+xml' }));
  try {
    const img = new Image();
    await new Promise((ok, bad) => { img.onload = ok; img.onerror = () => bad(new Error('could not render the figure')); img.src = url; });
    const c = document.createElement('canvas'); c.width = Math.round(w * scale); c.height = Math.round(h * scale);
    const g = c.getContext('2d'); g.scale(scale, scale); g.drawImage(img, 0, 0, w, h);
    return await new Promise(ok => c.toBlob(ok, 'image/png'));
  } finally { URL.revokeObjectURL(url); }
}
export async function downloadPng(svg, name) { save(await pngBlob(svg), `${slug(name)}.png`); }

// The PDF embeds Source Sans 3 (TTF, loaded only when a PDF is asked for; jsPDF writes just the glyphs used).
// If the font cannot be loaded, it falls back to the built-in Helvetica (Latin-1 only), with
// subscripts, Greek letters and math signs spelled out.
const PDF_TEXT = [[/[₀-₉]/g, c => String(c.charCodeAt(0) - 0x2080)], [/−/g, '-'], [/≤/g, '<='], [/≥/g, '>='], [/≈/g, '~'],
  [/α/g, 'alpha'], [/β/g, 'beta'], [/ω/g, 'omega'], [/χ/g, 'chi'], [/η/g, 'eta'], [/λ/g, 'lambda'], [/ρ/g, 'rho'], [/…/g, '...'], [/–|—/g, '-']];
const pdfSafe = t => PDF_TEXT.reduce((s, [re, to]) => s.replace(re, to), t);
const PDF_FAMILY = 'SourceSans3';
let pdfFonts = null;   // [regular, semibold] as base64, or false when unavailable
async function pdfFontData() {
  if (pdfFonts != null) return pdfFonts;
  try {
    const [{ default: r }, { default: b }] = await Promise.all([import('../assets/fonts/SourceSans3-Regular.ttf?url'), import('../assets/fonts/SourceSans3-Semibold.ttf?url')]);
    pdfFonts = await Promise.all([b64(r), b64(b)]);
  } catch { pdfFonts = false; }
  return pdfFonts;
}

export async function pdfBlob(svg) {
  const [{ jsPDF }, { svg2pdf }, fonts] = await Promise.all([import('jspdf'), import('svg2pdf.js'), pdfFontData()]);
  const { clone, w, h } = standaloneSvg(svg);
  const pt = 0.75;   // CSS px -> pt
  const doc = new jsPDF({ orientation: w >= h ? 'landscape' : 'portrait', unit: 'pt', format: [w * pt, h * pt], compress: true });
  if (fonts) {
    doc.addFileToVFS('SourceSans3-Regular.ttf', fonts[0]); doc.addFont('SourceSans3-Regular.ttf', PDF_FAMILY, 'normal');
    doc.addFileToVFS('SourceSans3-Semibold.ttf', fonts[1]); doc.addFont('SourceSans3-Semibold.ttf', PDF_FAMILY, 'bold');
    clone.setAttribute('font-family', PDF_FAMILY);
  } else {
    clone.querySelectorAll('text, tspan').forEach(t => { for (const n of t.childNodes) if (n.nodeType === 3) n.nodeValue = pdfSafe(n.nodeValue); });
    clone.setAttribute('font-family', 'helvetica');
  }
  // svg2pdf reads layout from the DOM, so the clone is attached (off screen) while it is converted
  const host = document.createElement('div'); host.style.cssText = 'position:fixed;left:-10000px;top:0;';
  host.appendChild(clone); document.body.appendChild(host);
  try { await svg2pdf(clone, doc, { x: 0, y: 0, width: w * pt, height: h * pt }); }
  finally { host.remove(); }
  return doc.output('blob');
}
export async function downloadPdf(svg, name) { save(await pdfBlob(svg), `${slug(name)}.pdf`); }

/** Rows (array of objects) as a CSV download. */
export function downloadCsv(rows, name) {
  if (!rows?.length) return false;
  const cols = [...new Set(rows.flatMap(r => Object.keys(r)))];
  // text that a spreadsheet would read as a formula (sample and taxon names come from user files) gets a leading '
  const cell = v => {
    if (v == null || (typeof v === 'number' && !Number.isFinite(v))) return '';
    let t = String(v); if (typeof v !== 'number' && /^[=+\-@\t\r]/.test(t) && !/^-?\d/.test(t)) t = `'${t}`;
    return /[",\n\r]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t;
  };
  save(new Blob([[cols.join(','), ...rows.map(r => cols.map(c => cell(r[c])).join(','))].join('\n') + '\n'], { type: 'text/csv' }), `${slug(name)}.csv`);
  return true;
}
