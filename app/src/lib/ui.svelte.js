import { flushSync } from 'svelte';
// Shared open/closed state for collapsible sections and figures. "Expand all" / "Collapse all" bump `ver`;
// each Section and Figure applies `open` when it sees a new version. Printing opens everything.
export const fold = $state({ open: true, ver: 0, prefix: '' });   // prefix: dataset name for download file names
export function setAll(open) { fold.open = open; fold.ver++; }
if (typeof window !== 'undefined') window.addEventListener('beforeprint', () => { setAll(true); flushSync(); document.querySelectorAll('details.all-params').forEach(d => d.open = true); });

// Screen theme: 'system' (follow the OS), 'light' (agar ground), 'white' or 'dark'. Kept in this browser only.
// index.html applies the saved choice before the app loads, so the page does not flash.
const THEMES = ['system', 'light', 'white', 'dark'];
const saved = (() => { try { return localStorage.getItem('nbiome-theme'); } catch { return null; } })();
export const theme = $state({ value: THEMES.includes(saved) ? saved : 'system' });
export function setTheme(v) {
  theme.value = THEMES.includes(v) ? v : 'system';
  const html = document.documentElement;
  if (theme.value === 'system') html.removeAttribute('data-theme'); else html.setAttribute('data-theme', theme.value);
  try { localStorage.setItem('nbiome-theme', theme.value); } catch {}
}
