import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
const UNK = 0, EMP = 1, FIL = 2;
let work = 0, nodes = 0, gwork = 0;
let WC = 40000;
const NC = 1500;
const GC = 300000;
const PT = 800;
function mk(cells, clue) {
  const k = clue.length, n = cells.length;
  const bOf = [], rOf = [], idxMap = [];
  for (let b = 0; b <= k; b++) {
    idxMap[b] = idxMap[b] || [];
    idxMap[b][0] = bOf.length; bOf.push(b); rOf.push(0);
    if (b < k) for (let r = 1; r <= clue[b]; r++) {
      idxMap[b + 1] = idxMap[b + 1] || [];
      idxMap[b + 1][r] = bOf.length; bOf.push(b + 1); rOf.push(r);
    }
  }
  const S = bOf.length, idx = (b, r) => idxMap[b][r];
  const trF = new Int16Array(S), trE = new Int16Array(S), end = new Uint8Array(S);
  for (let s = 0; s < S; s++) {
    const b = bOf[s], r = rOf[s];
    trF[s] = r === 0 ? (b < k ? idx(b + 1, 1) : -1)
                     : (r < clue[b - 1] ? idx(b, r + 1) : -1);
    trE[s] = r === 0 ? idx(b, 0) : (r === clue[b - 1] ? idx(b, 0) : -1);
  }
  end[idx(k, 0)] = 1;
  if (k > 0) end[idx(k, clue[k - 1])] = 1;
  return { cells, clue, n, S, trF, trE, end };
}
const MAXN = 70, MAXS = 160;
const fwd = Array.from({ length: MAXN + 1 }, () => new Uint8Array(MAXS));
const bwd = Array.from({ length: MAXN + 1 }, () => new Uint8Array(MAXS));
const fC = Array.from({ length: MAXN + 1 }, () => new Float64Array(MAXS));
const bC = Array.from({ length: MAXN + 1 }, () => new Float64Array(MAXS));
const snap = new Int8Array(MAXN);
function sl(L, g) {
  work++; gwork++;
  const { cells, n, S, trF, trE, end } = L;
  for (let i = 0; i <= n; i++) { fwd[i].fill(0, 0, S); bwd[i].fill(0, 0, S); }
  fwd[0][0] = 1;
  for (let i = 0; i < n; i++) {
    const v = g[cells[i]], fe = fwd[i], fn = fwd[i + 1];
    for (let s = 0; s < S; s++) {
      if (!fe[s]) continue;
      if (v !== FIL && trE[s] >= 0) fn[trE[s]] = 1;
      if (v !== EMP && trF[s] >= 0) fn[trF[s]] = 1;
    }
  }
  let ok = false;
  for (let s = 0; s < S; s++) if (fwd[n][s] && end[s]) { ok = true; break; }
  if (!ok) return -1;
  for (let s = 0; s < S; s++) bwd[n][s] = end[s] ? 1 : 0;
  for (let i = n - 1; i >= 0; i--) {
    const v = g[cells[i]], be = bwd[i], bn = bwd[i + 1];
    for (let s = 0; s < S; s++) {
      let good = 0;
      if (v !== FIL && trE[s] >= 0 && bn[trE[s]]) good = 1;
      if (!good && v !== EMP && trF[s] >= 0 && bn[trF[s]]) good = 1;
      be[s] = good;
    }
  }
  let changed = 0;
  for (let i = 0; i < n; i++) {
    const ci = cells[i], v = g[ci];
    if (v !== UNK) continue;
    let canE = 0, canF = 0;
    for (let s = 0; s < S; s++) {
      if (!fwd[i][s]) continue;
      if (trE[s] >= 0 && bwd[i + 1][trE[s]]) canE = 1;
      if (trF[s] >= 0 && bwd[i + 1][trF[s]]) canF = 1;
      if (canE && canF) break;
    }
    if (!canE && !canF) return -1;
    if (canF && !canE) { g[ci] = FIL; changed = 1; }
    else if (canE && !canF) { g[ci] = EMP; changed = 1; }
  }
  return changed;
}
function cl(L, g) {
  const { cells, n, S, trF, trE, end } = L;
  for (let i = 0; i <= n; i++) fC[i].fill(0, 0, S);
  fC[0][0] = 1;
  for (let i = 0; i < n; i++) {
    const v = g[cells[i]];
    for (let s = 0; s < S; s++) {
      const c = fC[i][s];
      if (!c) continue;
      if (v !== FIL && trE[s] >= 0) fC[i + 1][trE[s]] += c;
      if (v !== EMP && trF[s] >= 0) fC[i + 1][trF[s]] += c;
    }
  }
  let tot = 0;
  for (let s = 0; s < S; s++) if (end[s]) tot += fC[n][s];
  return tot;
}
function mg(L, g, w, out) {
  const { cells, n, S, trF, trE, end } = L;
  for (let i = 0; i <= n; i++) { fC[i].fill(0, 0, S); bC[i].fill(0, 0, S); }
  fC[0][0] = 1;
  for (let i = 0; i < n; i++) {
    const v = g[cells[i]], wi = w ? w[i] : 1;
    for (let s = 0; s < S; s++) {
      const c = fC[i][s];
      if (!c) continue;
      if (v !== FIL && trE[s] >= 0) fC[i + 1][trE[s]] += c;
      if (v !== EMP && trF[s] >= 0) fC[i + 1][trF[s]] += c * wi;
    }
  }
  let tot = 0;
  for (let s = 0; s < S; s++) if (end[s]) tot += fC[n][s];
  if (tot <= 0) { out.fill(0.5); return; }
  for (let s = 0; s < S; s++) bC[n][s] = end[s] ? 1 : 0;
  for (let i = n - 1; i >= 0; i--) {
    const v = g[cells[i]], wi = w ? w[i] : 1;
    for (let s = 0; s < S; s++) {
      let c = 0;
      if (v !== FIL && trE[s] >= 0) c += bC[i + 1][trE[s]];
      if (v !== EMP && trF[s] >= 0) c += wi * bC[i + 1][trF[s]];
      bC[i][s] = c;
    }
  }
  for (let i = 0; i < n; i++) {
    const wi = w ? w[i] : 1;
    let f = 0;
    for (let s = 0; s < S; s++) {
      const c = fC[i][s];
      if (!c) continue;
      if (trF[s] >= 0) f += c * wi * bC[i + 1][trF[s]];
    }
    out[i] = f / tot;
  }
}
function placements(L, g, cap) {
  const { cells, clue, n } = L, k = clue.length, res = [];
  const cur = new Uint8Array(n);
  const minTail = new Int16Array(k + 1);
  for (let b = k - 1; b >= 0; b--) minTail[b] = minTail[b + 1] + clue[b] + 1;
  (function rec(b, pos) {
    if (res.length >= cap) return;
    if (b === k) {
      for (let i = pos; i < n; i++) if (g[cells[i]] === FIL) return;
      for (let i = pos; i < n; i++) cur[i] = EMP;
      res.push(cur.slice());
      return;
    }
    const latest = n - minTail[b] + 1;
    for (let s = pos; s <= latest; s++) {
      let bad = false;
      for (let i = pos; i < s; i++) if (g[cells[i]] === FIL) { bad = true; break; }
      if (bad) break;
      for (let i = s; i < s + clue[b]; i++) if (g[cells[i]] === EMP) { bad = true; break; }
      if (bad) continue;
      if (s + clue[b] < n && g[cells[s + clue[b]]] === FIL) continue;
      for (let i = pos; i < s; i++) cur[i] = EMP;
      for (let i = s; i < s + clue[b]; i++) cur[i] = FIL;
      if (s + clue[b] < n) cur[s + clue[b]] = EMP;
      rec(b + 1, s + clue[b] + 1);
      if (res.length >= cap) return;
    }
  })(0, 0);
  return res;
}
function solve(W, H, rc, cc) {
  work = 0; nodes = 0;
  WC = W * H <= 2500 ? 40000 : 25000;
  const N = W * H;
  const rows = [], cols = [];
  for (let r = 0; r < H; r++) {
    const cells = [];
    for (let c = 0; c < W; c++) cells.push(r * W + c);
    rows.push(mk(cells, rc[r]));
  }
  for (let c = 0; c < W; c++) {
    const cells = [];
    for (let r = 0; r < H; r++) cells.push(r * W + c);
    cols.push(mk(cells, cc[c]));
  }
  const lines = rows.concat(cols);
  const grid = new Int8Array(N);
  const stack = [];
  const inQ = new Uint8Array(lines.length);
  const pushLine = (li) => { if (!inQ[li]) { inQ[li] = 1; stack.push(li); } };
  const uc = (g) => { let n = 0; for (let i = 0; i < N; i++) if (g[i] === UNK) n++; return n; };
  function pg(g, seeds) {
    stack.length = 0; inQ.fill(0);
    if (seeds) for (const li of seeds) pushLine(li);
    else for (let i = 0; i < lines.length; i++) pushLine(i);
    while (stack.length) {
      if (work > WC || gwork > GC) return 0;
      const li = stack.pop();
      inQ[li] = 0;
      const L = lines[li];
      for (let t = 0; t < L.n; t++) snap[t] = g[L.cells[t]];
      const ch = sl(L, g);
      if (ch < 0) return -1;
      if (ch) {
        for (let t = 0; t < L.n; t++) {
          if (snap[t] !== UNK || g[L.cells[t]] === UNK) continue;
          const ci = L.cells[t];
          pushLine(li < H ? H + (ci % W) : Math.floor(ci / W));
        }
      }
    }
    return uc(g) === 0 ? 1 : 0;
  }
  function probe(g, trials) {
    let done = 0;
    const order = [];
    const counts = new Float64Array(lines.length);
    for (let li = 0; li < lines.length; li++) counts[li] = cl(lines[li], g);
    for (let i = 0; i < N; i++) {
      if (g[i] !== UNK) continue;
      const r = Math.floor(i / W), c = i % W;
      order.push([Math.min(counts[r], counts[H + c]), i]);
    }
    order.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    for (const [, i] of order) {
      if (g[i] !== UNK || done >= trials || work > WC || gwork > GC) break;
      const seeds = [Math.floor(i / W), H + (i % W)];
      for (const v of [FIL, EMP]) {
        const t = g.slice();
        t[i] = v;
        const r = pg(t, seeds);
        done++;
        if (r < 0) {
          g[i] = v === FIL ? EMP : FIL;
          const r2 = pg(g, seeds);
          if (r2 === 1) return 1;
          if (r2 < 0) return -1;
          break;
        }
        if (r === 1) { g.set(t); return 1; }
        if (done >= trials || work > WC || gwork > GC) break;
      }
    }
    return 0;
  }
  const marg = new Float64Array(MAXN);
  const wline = new Float64Array(MAXN);
  function bf(g) {
    const bel = new Float64Array(N);
    const rb = new Float64Array(N), cb = new Float64Array(N);
    let filled = 0;
    for (const r of rc) for (const b of r) filled += b;
    const d = Math.min(0.95, Math.max(0.05, filled / N));
    rb.fill(d); cb.fill(d);
    const rowM = new Float64Array(N), colM = new Float64Array(N);
    const odds = (p) => Math.min(20, Math.max(0.05, p / (1 - p)));
    for (let round = 0; round < 4; round++) {
      for (let r = 0; r < H; r++) {
        for (let c = 0; c < W; c++) wline[c] = g[r * W + c] === UNK ? odds(cb[r * W + c]) : 1;
        mg(rows[r], g, wline, marg);
        for (let c = 0; c < W; c++) rowM[r * W + c] = marg[c];
        for (let c = 0; c < W; c++) rb[r * W + c] = 0.5 * rb[r * W + c] + 0.5 * marg[c];
      }
      for (let c = 0; c < W; c++) {
        for (let r = 0; r < H; r++) wline[r] = g[r * W + c] === UNK ? odds(rb[r * W + c]) : 1;
        mg(cols[c], g, wline, marg);
        for (let r = 0; r < H; r++) colM[r * W + c] = marg[r];
        for (let r = 0; r < H; r++) cb[r * W + c] = 0.5 * cb[r * W + c] + 0.5 * marg[r];
      }
    }
    const pd = d / (1 - d);
    for (let i = 0; i < N; i++) {
      if (g[i] === FIL) { bel[i] = 1; continue; }
      if (g[i] === EMP) { bel[i] = 0; continue; }
      const rm = Math.min(0.99, Math.max(0.01, rb[i])), cm = Math.min(0.99, Math.max(0.01, cb[i]));
      const o = (rm / (1 - rm)) * (cm / (1 - cm)) / pd;
      bel[i] = Math.min(0.99, Math.max(0.01, o / (1 + o)));
    }
    return bel;
  }
  function dc(g) {
    for (let round = 0; round < 5; round++) {
      const r = pg(g, null);
      if (r === 1) return 1;
      if (r < 0) return -1;
      const b = bf(g);
      const cands = [];
      for (let i = 0; i < N; i++) if (g[i] === UNK) cands.push([Math.abs(b[i] - 0.5), i]);
      cands.sort((x, y) => y[0] - x[0]);
      let fixed = 0;
      for (let t = 0; t < Math.min(40, cands.length); t++) {
        const [cert, i] = cands[t];
        if (cert < 0.47) break;
        g[i] = b[i] >= 0.5 ? FIL : EMP;
        fixed++;
      }
      if (!fixed) return 0;
    }
    return 0;
  }
  let bel = null;
  function dfs(g, depth, seeds) {
    nodes++;
    if (nodes > NC || work > WC || gwork > GC || depth > 80) return 0;
    const r = pg(g, seeds);
    if (r === 1) return 1;
    if (r < 0) return -1;
    if (probe(g, depth === 0 ? PT : 60) === 1) return 1;
    if (work > WC || gwork > GC) return 0;
    let best = -1, bestCount = 25;
    const cand = [];
    for (let li = 0; li < lines.length; li++) {
      let u = 0;
      for (const ci of lines[li].cells) if (g[ci] === UNK) u++;
      cand.push([u, li]);
    }
    cand.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    for (let t = 0; t < Math.min(12, cand.length); t++) {
      const li = cand[t][1];
      const c = cl(lines[li], g);
      if (c === 0) return -1;
      if (c > 1 && c < bestCount) { best = li; bestCount = c; if (c === 2) break; }
    }
    if (best >= 0) {
      const L = lines[best];
      const pl = placements(L, g, 25);
      mg(L, g, null, marg);
      const score = (p) => { let s = 0; for (let i = 0; i < L.n; i++) s += p[i] === FIL ? Math.log(Math.max(marg[i], 1e-9)) : Math.log(Math.max(1 - marg[i], 1e-9)); return s; };
      pl.sort((a, b) => score(b) - score(a));
      const cross = [];
      for (let li = 0; li < lines.length; li++) if ((best < H) !== (li < H)) cross.push(li);
      for (const p of pl) {
        const t = g.slice();
        for (let i = 0; i < L.n; i++) t[L.cells[i]] = p[i];
        const d = dfs(t, depth + 1, cross);
        if (d === 1) { g.set(t); return 1; }
        if (nodes > NC || work > WC || gwork > GC) return 0;
      }
      return 0;
    }
    let bi = -1, bd = -1;
    for (let i = 0; i < N; i++) {
      if (g[i] !== UNK) continue;
      const d = Math.abs(bel[i] - 0.5);
      if (d > bd) { bd = d; bi = i; }
    }
    if (bi < 0) return 0;
    const cs = [Math.floor(bi / W), H + (bi % W)];
    const firstV = bel[bi] >= 0.5 ? FIL : EMP;
    for (const v of [firstV, firstV === FIL ? EMP : FIL]) {
      const t = g.slice();
      t[bi] = v;
      const d = dfs(t, depth + 1, cs);
      if (d === 1) { g.set(t); return 1; }
      if (nodes > NC || work > WC || gwork > GC) return 0;
    }
    return 0;
  }
  let st = pg(grid, null);
  if (st !== 1) {
    if (probe(grid, PT) !== 1) {
      const saved = grid.slice();
      const dr = dc(grid);
      if (dr === 1) st = 1;
      else if (dr < 0) grid.set(saved);
      if (st !== 1) {
        bel = bf(grid);
        dfs(grid, 0, null);
      }
    }
  }
  if (!bel) bel = bf(grid);
  for (let i = 0; i < N; i++) {
    if (grid[i] === UNK) grid[i] = bel[i] >= 0.5 ? FIL : EMP;
  }
  return grid;
}
for (const id of readdirSync(I).sort()) {
  const lines = readFileSync(join(I, id, 'puzzle.txt'), 'utf8').trim().split('\n');
  const [W, H] = lines[0].split(' ').map(Number);
  const parse = (s) => (s.trim() === '0' ? [] : s.trim().split(/\s+/).map(Number));
  const rc = lines.slice(1, 1 + H).map(parse);
  const cc = lines.slice(1 + H, 1 + H + W).map(parse);
  const g = solve(W, H, rc, cc);
  const out = [];
  for (let r = 0; r < H; r++) {
    let s = '';
    for (let c = 0; c < W; c++) s += g[r * W + c] === FIL ? '#' : '.';
    out.push(s);
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), out.join('\n') + '\n');
}
