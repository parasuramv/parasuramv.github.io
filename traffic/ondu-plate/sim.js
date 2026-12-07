/* LWR network solver in JavaScript: a port of src/trafficflow/network.py
   (LTM links, Tampere node model, partial FIFO by lanes) and control.py
   (fixed time-of-day plans with offsets, common cycle, queue-responsive rule).

   Input is the JSON written by src/trafficflow/spec.py.  Every operation
   follows the Python step in the same order, so the two agree to rounding;
   tests/test_js_port.py checks that.  Runs in a browser, a web worker or node.

   Parameters are ILLUSTRATIVE AND UNCALIBRATED (see the repository README). */
(function (root) {
'use strict';

const pymod = (a, c) => { let m = a % c; if (m !== 0 && m < 0) m += c; return m; };   // Python float %
const pyRound = x => (Math.abs(x % 1) === 0.5 ? 2 * Math.round(x / 2) : Math.round(x));  // round half to even

function interp(x, xp, fp) {                       // numpy.interp for increasing xp
  const n = xp.length;
  if (x <= xp[0]) return fp[0];
  if (x >= xp[n - 1]) return fp[n - 1];
  let j = 0;
  while (xp[j + 1] <= x) j++;
  const slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
  return slope * (x - xp[j]) + fp[j];
}

// ---------------------------------------------------------------- links
class LTM {
  constructor(s, dt) {
    this.L = s.L; this.vf = s.vf; this.w = s.w; this.qmax = s.qmax; this.kj = s.kj; this.n = s.n;
    if (dt > this.L / this.vf * (1 + 1e-9)) throw new Error('dt > L/vf on link ' + s.id);
    this.dt = dt;
    this.H = Math.ceil(this.L / this.w / dt) + 3;
    this.Ub = new Float64Array(this.H); this.Db = new Float64Array(this.H);
    this.step = 0;
  }
  lag(buf, lagSteps) {                              // k0 = 0: the prehistory is zero
    const j = this.step + 1 - lagSteps, i = Math.floor(j + 1e-9), f = Math.min(Math.max(j - i, 0.0), 1.0);
    const H = this.H, n = this.step;
    const a = i >= 0 ? buf[i % H] : 0.0;
    if (f === 0.0) return a;
    const i1 = Math.min(i + 1, n);
    const b = i1 >= 0 ? buf[i1 % H] : 0.0;
    return (1 - f) * a + f * b;
  }
  sending() {
    const u = this.lag(this.Ub, this.L / this.vf / this.dt);
    return Math.min(this.qmax * this.dt, u - this.Db[this.step % this.H]) / this.dt;
  }
  receiving() {
    const d = this.lag(this.Db, this.L / this.w / this.dt);
    return Math.min(this.qmax * this.dt, d + this.kj * this.L - this.Ub[this.step % this.H]) / this.dt;
  }
  push(fin, fout) {
    const H = this.H, n = this.step;
    const U = this.Ub[n % H] + fin * this.dt, D = this.Db[n % H] + fout * this.dt;
    this.step = n + 1;
    this.Ub[(n + 1) % H] = U; this.Db[(n + 1) % H] = D;
  }
  curve(buf, s) {
    if (s <= 0) return 0.0;
    const dt = this.dt, j = s / dt;
    let i = Math.floor(j + 1e-9);
    const f = Math.min(Math.max(j - i, 0.0), 1.0);
    i = Math.min(i, this.step);
    const i1 = Math.min(i + 1, this.step);
    const val = ii => (ii >= 0 ? buf[ii % this.H] : 0.0);
    return (1 - f) * val(i) + f * val(i1);
  }
  // N at the n+1 drawing interfaces, now (= interface_counts in Python)
  counts(out, off) {
    const t = this.step * this.dt, L = this.L, n = this.n, step = L / n;
    for (let i = 0; i <= n; i++) {
      const x = i === n ? L : i * step;
      out[off + i] = Math.min(this.curve(this.Ub, t - x / this.vf), this.curve(this.Db, t - (L - x) / this.w) + this.kj * (L - x));
    }
  }
}

// ---------------------------------------------------------------- node models
function nodeModel(S, R0, P, C) {
  const nI = P.length, nO = R0.length, R = R0.slice();
  const q = Array.from({ length: nI }, () => new Float64Array(nO));
  const U = [];
  for (let j = 0; j < nO; j++) {
    const u = [];
    for (let i = 0; i < nI; i++) if (S[i] > 0 && S[i] * P[i][j] > 0) u.push(i);
    U.push(u);
  }
  let J = [];
  for (let j = 0; j < nO; j++) if (U[j].length) J.push(j);
  while (J.length) {
    let js = -1, amin = Infinity;
    const a = {};
    for (const j of J) {
      let den = 0; for (const i of U[j]) den += C[i] * P[i][j];
      a[j] = R[j] / den;
      if (js < 0 || a[j] < amin) { js = j; amin = a[j]; }
    }
    const dc = U[js].filter(i => S[i] <= a[js] * C[i]);
    const fixed = dc.length ? dc.map(i => [i, S[i]]) : U[js].map(i => [i, a[js] * C[i]]);
    for (const [i, qi] of fixed) {
      for (let j = 0; j < nO; j++) { q[i][j] = qi * P[i][j]; R[j] -= q[i][j]; }
      for (let j = 0; j < nO; j++) { const k = U[j].indexOf(i); if (k >= 0) U[j].splice(k, 1); }
    }
    if (!dc.length) J = J.filter(j => j !== js);
    J = J.filter(j => U[j].length);
    for (let j = 0; j < nO; j++) R[j] = Math.max(R[j], 0.0);
  }
  return q;
}

function nodeModelPartial(S, R, P, C, mu, warm, iters = 200, tol = 1e-10) {
  const nI = P.length, nO = R.length;
  const Sij = P.map((row, i) => row.map(p => S[i] * p));
  const mov = [];
  for (let i = 0; i < nI; i++) for (let j = 0; j < nO; j++) if (Sij[i][j] > 0) mov.push([i, j]);
  if (!mov.length) return Array.from({ length: nI }, () => new Float64Array(nO));
  const onehot = mov.map(([, j]) => { const r = new Array(nO).fill(0.0); r[j] = 1.0; return r; });
  const Cm = mov.map(([i, j]) => C[i] * P[i][j]);
  const multi = [];
  for (let i = 0; i < nI; i++) { let c = 0; for (let j = 0; j < nO; j++) if (Sij[i][j] > 0) c++; if (c > 1) multi.push(i); }
  let cap = Sij.map(r => r.slice());
  if (warm.ratio && warm.ratio.length === nI && warm.ratio[0].length === nO && multi.length) {
    cap = Sij.map((r, i) => r.map((v, j) => v * warm.ratio[i][j]));
    for (let i = 0; i < nI; i++) if (!multi.includes(i)) cap[i] = Sij[i].slice();
  }
  let q;
  for (let it = 0; it < iters; it++) {
    const qm = nodeModel(mov.map(([i, j]) => cap[i][j]), R, onehot, Cm);
    q = Array.from({ length: nI }, () => new Float64Array(nO));
    mov.forEach(([i, j], m) => { let s = 0; for (let k = 0; k < nO; k++) s += qm[m][k]; q[i][j] = s; });
    if (!multi.length) break;
    const block = Sij.map((r, i) => r.map((v, j) => {
      const held = v > 0 && q[i][j] < cap[i][j] - 1e-12;
      const rr = held ? q[i][j] / Math.max(v, 1e-300) : 1.0;
      return 1.0 - mu[i][j] * (1.0 - rr);
    }));
    const nw = Sij.map(r => r.slice());
    for (const i of multi) for (let j = 0; j < nO; j++) if (Sij[i][j] > 0) {
      let m = 1.0;
      for (let jj = 0; jj < nO; jj++) if (jj !== j && Sij[i][jj] > 0) m = Math.min(m, block[i][jj]);
      nw[i][j] = Sij[i][j] * m;
    }
    let close = true;
    for (let i = 0; i < nI && close; i++) for (let j = 0; j < nO; j++) if (!(Math.abs(nw[i][j] - cap[i][j]) <= tol)) { close = false; break; }
    if (close) break;
    cap = cap.map((r, i) => r.map((v, j) => 0.5 * v + 0.5 * nw[i][j]));
  }
  warm.ratio = Sij.map((r, i) => r.map((v, j) => (v > 0 ? cap[i][j] / Math.max(v, 1e-300) : 1.0)));
  return q;
}

// ---------------------------------------------------------------- signals
function rescale(plan, cycle) {                     // control.rescale
  const n = plan.phases.length, availOld = plan.cycle - n * plan.lost, avail = cycle - n * plan.lost;
  if (!(avail > n)) throw new Error('cycle ' + cycle + ' too short');
  const g = plan.phases.map(p => Math.max(1.0, pyRound(p.green * avail / availOld)));
  let k = 0; for (let i = 1; i < g.length; i++) if (g[i] > g[k]) k = i;
  g[k] += avail - g.reduce((a, b) => a + b, 0);
  return { h0: plan.h0, cycle: cycle, lost: plan.lost, phases: plan.phases.map((p, i) => ({ members: p.members.slice(), green: g[i] })) };
}

class Control {
  constructor(sig, nIn, t0) {
    Object.assign(this, { mode: sig.mode, offset: sig.offset, gmin: sig.gmin, gmaxFactor: sig.gmax_factor, gap: sig.gap, plans: sig.plans, nIn, t0 });
    const c = new Set(); for (const p of sig.plans) for (const ph of p.phases) for (const i of ph.members) c.add(i);
    this.controlled = [...c].sort((a, b) => a - b);
    this.k = 0; this.tau = 0.0; this.clearing = false;
    this.log = [];                                  // (t, phase) at every green start, actuated only
  }
  planAt(t) {
    const h = this.t0 + t / 3600.0;
    let best = null;
    for (const p of this.plans) if (p.h0 <= h && (best === null || p.h0 > best.h0)) best = p;
    return best !== null ? best : this.plans[0];
  }
  fixed(t) {
    const G = new Float64Array(this.nIn).fill(1.0);
    const p = this.planAt(t);
    for (const i of this.controlled) G[i] = 0.0;
    let start = 0.0;
    for (const ph of p.phases) {
      if (pymod(t - this.offset - start, p.cycle) < ph.green) for (const i of ph.members) G[i] = 1.0;
      start += ph.green + p.lost;
    }
    return G;
  }
  greens(t) {
    if (this.mode === 'fixed') return this.fixed(t);
    const G = new Float64Array(this.nIn).fill(1.0);
    for (const i of this.controlled) G[i] = 0.0;
    if (!this.clearing) { const p = this.planAt(t); for (const i of p.phases[this.k % p.phases.length].members) G[i] = 1.0; }
    return G;
  }
  advance(dt, t, S, C) {
    if (this.mode === 'fixed') return;
    const p = this.planAt(t), n = p.phases.length;
    this.tau += dt;
    if (this.clearing) {
      if (this.tau >= p.lost - 1e-9) { this.clearing = false; this.k = (this.k + 1) % n; this.tau = 0.0; this.log.push([t + dt, this.k]); }
      return;
    }
    const ph = p.phases[this.k % n];
    const busy = ph.members.some(i => S[i] >= this.gap * C[i]);
    if (this.tau >= this.gmaxFactor * ph.green - 1e-9 || (this.tau >= this.gmin - 1e-9 && !busy)) {
      if (p.lost > 0) { this.clearing = true; this.tau = 0.0; }
      else { this.k = (this.k + 1) % n; this.tau = 0.0; this.log.push([t + dt, this.k]); }
    }
  }
}

// ---------------------------------------------------------------- network
class Sim {
  constructor(spec) {
    this.spec = spec; this.dt = spec.dt; this.t0 = spec.t0_hour;
    this.links = spec.links.map(s => new LTM(s, spec.dt));
    this.offsets = []; let off = 0;
    for (const l of this.links) { this.offsets.push(off); off += l.n + 1; }
    this.interfaces = off;
    const H = spec.profile.hours;
    this.sources = spec.sources.map(s => {
      const f = spec.profile.knots[s.kind];
      return { qmax: s.qmax, demand: t => s.peak * interp(this.t0 + t / 3600.0, H, f), queue: 0.0, arrived: 0.0, entered: 0.0 };
    });
    this.sinks = spec.sinks.map(s => {
      const g = s.gate;
      return { supply: g ? (t => (pymod(t - g.offset, g.cycle) < g.green ? g.rate : 0.0)) : (() => s.rate), left: 0.0 };
    });
    this.nodes = spec.nodes.map(nd => ({
      ins: nd.inputs, outs: nd.outputs, P: nd.P, C: nd.C, mu: nd.mu, warm: {},
      ctl: nd.signal ? new Control(nd.signal, nd.inputs.length, spec.t0_hour) : null, osm: nd.osm,
    }));
    this.nstep = 0; this.t = 0.0;
    this.Fin = new Float64Array(this.links.length); this.Fout = new Float64Array(this.links.length);
  }
  step() {
    const dt = this.dt, t = this.t;
    for (const s of this.sources) { const a = s.demand(t) * dt; s.queue += a; s.arrived += a; }
    for (const nd of this.nodes) {
      const ctl = nd.ctl, G = ctl ? ctl.greens(t) : null;
      const S = [], C = [], Sraw = [];
      nd.ins.forEach(([kind, k], i) => {
        let d, c;
        if (kind === 'L') { d = this.links[k].sending(); c = this.links[k].qmax; }
        else { const s = this.sources[k]; d = s.queue > s.qmax * dt ? s.qmax : s.queue / dt; d = Math.min(d, s.qmax); c = s.qmax; }
        if (ctl) { Sraw.push(d); d *= G[i]; }
        S.push(d); C.push(c);
      });
      const R = nd.outs.map(([kind, k]) => (kind === 'L' ? this.links[k].receiving() : this.sinks[k].supply(t)));
      let q;
      if (!nd.ins.length) q = [];
      else if (nd.mu && nd.outs.length > 1) q = nodeModelPartial(S, R, nd.P, C, nd.mu, nd.warm);
      else q = nodeModel(S, R, nd.P, C);
      if (ctl) ctl.advance(dt, t, Sraw, C);
      const nO = nd.outs.length;
      nd.ins.forEach(([kind, k], i) => {
        let qi = 0; for (let j = 0; j < nO; j++) qi += q[i][j];
        if (kind === 'L') this.Fout[k] = qi;
        else { this.sources[k].queue -= qi * dt; this.sources[k].entered += qi * dt; }
      });
      nd.outs.forEach(([kind, k], j) => {
        let qj = 0; for (let i = 0; i < q.length; i++) qj += q[i][j];
        if (kind === 'L') this.Fin[k] = qj; else this.sinks[k].left += qj * dt;
      });
    }
    this.links.forEach((l, k) => l.push(this.Fin[k], this.Fout[k]));
    this.nstep += 1; this.t = this.nstep * dt;
  }
  counts(out) { this.links.forEach((l, k) => l.counts(out, this.offsets[k])); return out; }
  mass() { let m = 0; for (const l of this.links) m += l.Ub[l.step % l.H] - l.Db[l.step % l.H]; for (const s of this.sources) m += s.queue; return m; }
}

/* Apply page settings to a spec (returns a copy).
   settings: { exclusive: bool, commonCycle: number|null, signals: {key: {mode, offset}},
               cauvery: {offset}, actuated: {gmin, gmax_factor, gap},
               inflow: {scale, nodes: {sourceNodeId: factor}} }   (osmnet.build inflow=)
   spec.variants.exclusive holds the one-way-per-phase plans of the two Mekhri
   crossings (from Python, mekhri="dpr-exclusive"). */
function configure(base, st) {
  const spec = JSON.parse(JSON.stringify(base));
  st = st || {};
  for (const nd of spec.nodes) {
    const sig = nd.signal; if (!sig) continue;
    if (st.exclusive && spec.variants && spec.variants.exclusive[sig.key]) sig.plans = JSON.parse(JSON.stringify(spec.variants.exclusive[sig.key]));
    if (st.commonCycle) sig.plans = sig.plans.map(p => rescale(p, st.commonCycle));
    const c = (st.signals || {})[sig.key] || {};
    if (c.mode) sig.mode = c.mode;
    if (c.offset !== undefined) sig.offset = c.offset;
    if (st.actuated) { for (const k of ['gmin', 'gmax_factor', 'gap']) if (st.actuated[k] !== undefined) sig[k] = st.actuated[k]; }
  }
  if (st.inflow) {
    const nodes = st.inflow.nodes || {}, g = st.inflow.scale !== undefined ? st.inflow.scale : 1.0;
    for (const s of spec.sources) { const f = nodes[String(s.node)]; s.peak = s.peak * (g * (f !== undefined ? f : 1.0)); }
  }
  for (const s of spec.sinks) {
    const g = s.gate; if (!g) continue;
    if (st.commonCycle) { g.green = pyRound(g.green * st.commonCycle / g.cycle); g.cycle = st.commonCycle; }
    if (st.cauvery && st.cauvery.offset !== undefined) g.offset = st.cauvery.offset;
  }
  return spec;
}

/* The page's one-road example: a 300 m single-lane road, a fixed-time light, then 100 m on.
   arrivals in vehicles per hour (flat), green seconds per cycle.  Same solver as the map. */
function toySpec(arrivals, green, cycle) {
  const vf = 50 / 3.6, w = 5.0, kj = 0.15, qmax = vf * w * kj / (vf + w);
  const link = (id, L) => ({ id, L, vf, w, qmax, kj, n: Math.round(L / 10), lanes: 1 });
  const node = (inp, out, extra) => Object.assign({ osm: 'toy' + inp[1], inputs: [inp], outputs: [out], P: [[1.0]], C: [qmax], mu: null }, extra || {});
  return {
    dt: 1.0, t0_hour: 0.0, links: [link(1, 300.0), link(2, 100.0)],
    sources: [{ label: 'arrivals', node: 'toy-in', peak: arrivals / 3600.0, kind: 'flat', qmax }],
    sinks: [{ label: 'away', node: 'toy-out', rate: 2 * qmax }],
    nodes: [node(['S', 0], ['L', 0]),
            node(['L', 0], ['L', 1], { signal: { key: 'toy', mode: 'fixed', offset: 0, gmin: 5, gmax_factor: 1.5, gap: 0.2,
              plans: [{ h0: 0, cycle, lost: 0, phases: [{ members: [0], green }, { members: [], green: cycle - green }] }] } }),
            node(['L', 1], ['K', 0])],
    profile: { hours: [0, 1000], knots: { flat: [1, 1] } },
  };
}

/* Holden and Risebro's red light (Front Tracking for Hyperbolic Conservation Laws,
   2nd ed., Springer 2015, Example 1.6, pp. 10-16, Fig. 1.4): u_t + (u(1-u))_x = 0,
   u = 1/2 everywhere, a light at x = 0 red for 0 <= t < tb, then green.  Their exact
   entropy solution, in their normalised units (top speed 1, jam density 1).  For t < 0
   the road is uniform and the light green.  hrCount is the cumulative count N(x, t):
   N_x = -u, N_t = u(1-u), N(0, t) = the cars past the light by time t. */
function hrBreaks(t, tb) {
  if (t <= 0) return [];
  if (t <= tb) return [-t / 2, 0, t / 2];
  const s = t - tb;
  if (t <= 2 * tb) return [-t / 2, -s, s, t / 2];
  const r = Math.sqrt(tb * s); return [-r, r];
}
function hrDensity(x, t, tb) {
  if (t <= 0) return 0.5;
  const s = t - tb;
  if (t <= tb) return x < -t / 2 ? 0.5 : x < 0 ? 1.0 : x < t / 2 ? 0.0 : 0.5;
  if (t <= 2 * tb) return x < -t / 2 ? 0.5 : x < -s ? 1.0 : x < s ? 0.5 - x / (2 * s) : x < t / 2 ? 0.0 : 0.5;
  const r = Math.sqrt(tb * s);
  return x < -r || x > r ? 0.5 : 0.5 - x / (2 * s);
}
function hrCount(x, t, tb) {                       // u is piecewise linear: the midpoint rule is exact on each piece
  const Q = t <= 0 ? t / 4 : t <= tb ? 0.0 : (t - tb) / 4;
  const a = Math.min(0, x), b = Math.max(0, x);
  const pts = [a, ...hrBreaks(t, tb).filter(p => p > a && p < b), b];
  let I = 0.0;
  for (let i = 0; i + 1 < pts.length; i++) I += (pts[i + 1] - pts[i]) * hrDensity((pts[i] + pts[i + 1]) / 2, t, tb);
  return x >= 0 ? Q - I : Q + I;
}

const api = { Sim, LTM, nodeModel, nodeModelPartial, rescale, Control, configure, interp, pymod, pyRound, toySpec, hrDensity, hrCount, hrBreaks };
if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TrafficSim = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
