// Newick parsing and UniFrac distances (unweighted; weighted normalized as phyloseq::UniFrac).
// Tree representation: nodes in post-order (children before parents); root is the last node.

export function parseNewick(text) {
  const s = text.replace(/\[[^\]]*\]/g, '').trim().replace(/;\s*$/, '');
  let i = 0;
  const parent = [], length = [], name = [], isTip = [];
  const readLabel = () => {
    if (s[i] === "'") { let j = i + 1, out = ''; while (j < s.length) { if (s[j] === "'" && s[j + 1] === "'") { out += "'"; j += 2; } else if (s[j] === "'") break; else out += s[j++]; } i = j + 1; return out; }
    let j = i; while (j < s.length && !',():;'.includes(s[j])) j++; const out = s.slice(i, j).trim(); i = j; return out;
  };
  const readLen = () => { if (s[i] !== ':') return 0; i++; let j = i; while (j < s.length && !',();'.includes(s[j])) j++; const v = parseFloat(s.slice(i, j)); i = j; return Number.isFinite(v) ? v : 0; };
  // iterative parse to avoid recursion limits on big trees
  const stack = [[]];   // each frame: list of child node ids
  const newNode = () => { parent.push(-1); length.push(0); name.push(''); isTip.push(false); return parent.length - 1; };
  while (i < s.length) {
    const c = s[i];
    if (c === '(') { stack.push([]); i++; }
    else if (c === ',') { i++; }
    else if (c === ')') {
      i++;
      const kids = stack.pop(), id = newNode();
      for (const k of kids) parent[k] = id;
      name[id] = readLabel(); length[id] = readLen();
      stack[stack.length - 1].push(id);
    } else if (/\s/.test(c)) { i++; }
    else {
      const id = newNode(); isTip[id] = true; name[id] = readLabel(); length[id] = readLen();
      stack[stack.length - 1].push(id);
    }
  }
  const top = stack[0];
  if (top.length !== 1) throw new Error('Could not read the Newick tree (unbalanced parentheses).');
  const n = parent.length;   // ids are already post-order (children created before parents)
  return { parent: Int32Array.from(parent), length: Float64Array.from(length), name, isTip, root: top[0], n,
    tips: name.map((nm, k) => isTip[k] ? k : -1).filter(k => k >= 0) };
}

// Prepare a UniFrac context for a fixed taxon order. tipOf[t] = node id of taxon t (or -1 if absent).
export function unifracContext(tree, taxa) {
  const idx = new Map(); tree.tips.forEach(k => idx.set(tree.name[k], k));
  const tipOf = Int32Array.from(taxa, t => idx.has(t) ? idx.get(t) : -1);
  // depth from root to each node (for weighted normalisation)
  const depth = new Float64Array(tree.n);
  for (let k = tree.n - 1; k >= 0; k--) depth[k] = k === tree.root ? 0 : depth[tree.parent[k]] + tree.length[k];
  return { tree, tipOf, depth, missing: tipOf.filter(x => x < 0).length };
}

// rows: samples x taxa counts. Returns distances in R 'dist' order.
export function unifrac(rows, ctx, weighted) {
  const { tree, tipOf, depth } = ctx, N = tree.n, n = rows.length;
  // branch abundance per sample: count below each node (post-order accumulation)
  const A = rows.map(r => {
    const a = new Float64Array(N); let tot = 0;
    for (let t = 0; t < r.length; t++) if (tipOf[t] >= 0 && r[t] > 0) { a[tipOf[t]] += r[t]; tot += r[t]; }
    for (let k = 0; k < N; k++) if (k !== tree.root && a[k] > 0) a[tree.parent[k]] += a[k];
    return { a, tot };
  });
  const L = tree.length, root = tree.root, out = new Float64Array(n * (n - 1) / 2);
  const tipList = tree.tips;
  let p = 0;
  for (let j = 0; j < n; j++) for (let i = j + 1; i < n; i++) {
    const x = A[i], y = A[j];
    if (!weighted) {
      let uniq = 0, total = 0;
      for (let k = 0; k < N; k++) {
        if (k === root) continue;
        const px = x.a[k] > 0, py = y.a[k] > 0;
        if (px || py) { total += L[k]; if (px !== py) uniq += L[k]; }
      }
      out[p++] = total > 0 ? uniq / total : 0;
    } else {
      let u = 0, d = 0;
      // a sample with no reads on the tree has no proportions (all zero), instead of 0/0 = NaN
      const xt = x.tot || Infinity, yt = y.tot || Infinity;
      for (let k = 0; k < N; k++) if (k !== root) u += L[k] * Math.abs(x.a[k] / xt - y.a[k] / yt);
      for (const k of tipList) d += depth[k] * (x.a[k] / xt + y.a[k] / yt);
      out[p++] = d > 0 ? u / d : 0;
    }
  }
  return out;
}
