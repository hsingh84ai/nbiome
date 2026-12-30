// Starts Nbiome on this computer: installs the app's packages and builds it when needed, serves it on
// 127.0.0.1 and opens it in the browser. Run it through start.bat (Windows), start.command (macOS) or
// start.sh (Linux, macOS), which find or fetch Node.js first. Set NBIOME_NO_OPEN=1 to not open a browser.
import { spawn, spawnSync } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const root = path.dirname(fileURLToPath(import.meta.url)), app = path.join(root, 'app');
const mtime = f => { try { return fs.statSync(f).mtimeMs; } catch { return 0; } };
const read = f => { try { return fs.readFileSync(f, 'utf8'); } catch { return ''; } };
const newest = f => { const s = fs.statSync(f); return s.isDirectory() ? Math.max(0, ...fs.readdirSync(f).map(n => newest(path.join(f, n)))) : s.mtimeMs; };
function npm(args, env = {}) {
  console.log(`\n> npm ${args.join(' ')}`);
  const r = spawnSync(`npm ${args.join(' ')}`, { cwd: app, stdio: 'inherit', shell: true, env: { ...process.env, ...env } });   // shell: npm is npm.cmd on Windows
  if (r.status !== 0) { console.error(`\n"npm ${args.join(' ')}" failed. Nbiome was not started.`); process.exit(1); }
}

// 1. packages: missing, older than the lockfile, or installed on another system (a folder shared between Windows
//    and Linux holds the other system's binaries)
const here = `${process.platform}-${process.arch}`, stamp = path.join(app, 'node_modules', '.nbiome-platform');
const lock = path.join(app, 'node_modules', '.package-lock.json');
if (!mtime(lock) || mtime(path.join(app, 'package-lock.json')) > mtime(lock) || (read(stamp) || here) !== here) {
  console.log('Installing the packages the app is built with (first run, or they changed)');
  npm(['ci']);
}
fs.writeFileSync(stamp, here);

// 2. build: missing, not made by this script, or older than the sources. Self-hosted: webR and the R packages are
//    served from this folder, so the running app asks no other server for anything.
const built = path.join(app, 'dist', '.nbiome-start');
const sources = ['src', 'public', 'index.html', 'vite.config.js', 'package-lock.json', '../r/sd2_patch.R'].map(f => path.join(app, f));
if (!mtime(built) || Math.max(...sources.map(newest)) > mtime(built)) {
  console.log('Building the app (about a minute; needed on the first run and after an update)');
  npm(['run', 'build'], { VITE_SELF_HOSTED: '1' });
  fs.writeFileSync(built, new Date().toISOString());
}

// 3. serve (app/vite.config.js sets the address 127.0.0.1 and the headers the app needs) and open the browser
process.chdir(app);
const { preview } = await import(pathToFileURL(path.join(app, 'node_modules', 'vite', 'dist', 'node', 'index.js')).href);
const server = await preview({ preview: { port: 5199 } });   // the next free port if 5199 is taken
const url = server.resolvedUrls.local[0];
console.log(`\nNbiome is running at ${url}\nKeep this window open while you use it. Close it, or press Ctrl+C, to stop.`);
if (!process.env.NBIOME_NO_OPEN) {
  const [cmd, args] = process.platform === 'win32' ? ['cmd', ['/c', 'start', '', url]] : process.platform === 'darwin' ? ['open', [url]] : ['xdg-open', [url]];
  spawn(cmd, args, { stdio: 'ignore', detached: true }).on('error', () => console.log('Open that address in your browser.')).unref();
}
