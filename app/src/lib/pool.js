// Small worker pool: every worker gets the same dataset once, then tasks are queued round-robin.
export class Pool {
  constructor(size) {
    this.size = size; this.workers = []; this.queue = []; this.pending = new Map(); this.idle = []; this.nextId = 1;
  }
  async init(data) {
    const ready = [];
    for (let i = 0; i < this.size; i++) {
      const w = new Worker(new URL('./power.worker.js', import.meta.url), { type: 'module' });
      ready.push(new Promise((res, rej) => {
        w.onerror = e => { e.preventDefault?.(); rej(new Error(e.message || 'worker failed to start')); };
        w.onmessage = ({ data: m }) => {
          if (m.type === 'error' && m.init) { rej(new Error(m.message)); return; }
          if (m.type !== 'ready') return;
          w.onmessage = ev => this.#onMessage(w, ev.data);
          // after start-up, a crash or an unreadable message fails the task this worker was running
          w.onerror = e => { e.preventDefault?.(); this.#fail(w, new Error(e.message || 'a worker crashed')); };
          w.onmessageerror = () => this.#fail(w, new Error('a worker sent a message that could not be read'));
          res();
        };
      }));
      w.postMessage({ type: 'init', data });
      this.workers.push(w);
    }
    try { await Promise.all(ready); }
    catch (e) { this.terminate(); throw e; }
    this.idle = [...this.workers];
  }
  run(task, transfer = []) {
    return new Promise((resolve, reject) => {
      const id = this.nextId++;
      this.queue.push({ msg: { type: 'task', id, ...task }, transfer, resolve, reject, id });
      this.#pump();
    });
  }
  #pump() {
    while (this.idle.length && this.queue.length) {
      const w = this.idle.pop(), t = this.queue.shift();
      this.pending.set(t.id, { ...t, worker: w });
      w.postMessage(t.msg, t.transfer);
    }
  }
  #onMessage(w, m) {
    if (m.type !== 'result' && m.type !== 'error') return;
    const t = this.pending.get(m.id); this.pending.delete(m.id);
    this.idle.push(w); this.#pump();
    if (m.type === 'error') t?.reject(new Error(m.message)); else t?.resolve(m);
  }
  // a worker died: reject its task, drop it, and fail everything else if no worker is left
  #fail(w, err) {
    for (const [id, t] of this.pending) if (t.worker === w) { this.pending.delete(id); t.reject(err); }
    w.terminate(); this.workers = this.workers.filter(x => x !== w); this.idle = this.idle.filter(x => x !== w);
    if (!this.workers.length) { for (const t of this.queue) t.reject(err); this.queue = []; }
    else this.#pump();
  }
  terminate() {
    for (const w of this.workers) w.terminate();
    const err = new Error('cancelled');
    for (const t of this.pending.values()) t.reject(err);
    for (const t of this.queue) t.reject(err);
    this.workers = []; this.queue = []; this.pending.clear(); this.idle = [];
  }
}
