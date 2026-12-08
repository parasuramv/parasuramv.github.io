// Möbius playground solver: a line-by-line port of the Twisted Circle repository's
// playground/simulation.py, vendor/compact_schemes (Circle, PeriodicFrontTracker,
// SeamFrontTracker, seam policies) and vendor/fronttrack (DiscreteFlux, solve_riemann).
//
// Model: u_t + (g(θ)u²)_θ = 0, u(θ+2π) = −u(θ), g = 2 sin(θ/2). In the frame 0<θ<2π,
// y = ∫ g^{-1/2}, v = u√g give Burgers v_t + (v²)_y = 0 on a circle of length ℓ,
// except at the seam y = 0 = ℓ, which is resolved by a seam policy with b ≤ a.
// Numerical front tracking of a polygonal flux; an illustration, not a proof.
(function (root) {
'use strict';
const TWO_PI = 2 * Math.PI, EPS = 2.220446049250313e-16;

// ---------------------------------------------------------------- Burgers coordinate
// For θ ≤ π, Y(θ) = B_z(1/4,1/4) with z = sin²(θ/4). Substituting t = w⁴ gives
// B_z = 4∫_0^{z^{1/4}} (1−w⁴)^{−3/4} dw, a smooth integrand on w ≤ 2^{−1/4}.
// Tabulate F(W) with 5-point Gauss–Legendre per interval, interpolate by cubic Hermite.
const WMAX = Math.pow(2, -0.25), NTAB = 4096, HW = WMAX / NTAB;
const dF = w => 4 * Math.pow(1 - w ** 4, -0.75);
const GL = [[0, 128 / 225], [0.5384693101056831, 0.4786286704993665], [-0.5384693101056831, 0.4786286704993665],
            [0.9061798459386640, 0.2369268850561891], [-0.9061798459386640, 0.2369268850561891]];
const FT = new Float64Array(NTAB + 1);
for (let i = 0; i < NTAB; i++) {
  const a = i * HW, m = a + HW / 2; let s = 0;
  for (const [x, wt] of GL) s += wt * dF(m + x * HW / 2);
  FT[i + 1] = FT[i] + s * HW / 2;
}
function F(W) {
  if (W <= 0) return 0;
  if (W >= WMAX) return FT[NTAB];
  const i = Math.min(NTAB - 1, Math.floor(W / HW)), s = (W - i * HW) / HW, a = i * HW;
  const h00 = (1 + 2 * s) * (1 - s) ** 2, h10 = s * (1 - s) ** 2, h01 = s * s * (3 - 2 * s), h11 = s * s * (s - 1);
  return h00 * FT[i] + h10 * HW * dF(a) + h01 * FT[i + 1] + h11 * HW * dF(a + HW);
}
const ELL = 2 * FT[NTAB];                       // B(1/4,1/4) = Γ(1/4)²/√π ≈ 7.41630
const g = th => 2 * Math.sin(th / 2);

/** Integral of g^{-1/2} from 0 to θ, θ clipped to [0, 2π]. Reflects about π for accuracy. */
function Y(th) {
  th = Math.min(TWO_PI, Math.max(0, th));
  const head = Math.min(th, TWO_PI - th), y = F(Math.sqrt(Math.sin(head / 4)));
  return th <= Math.PI ? y : ELL - y;
}
/** Inverse Burgers coordinate, y clipped to [0, ℓ]. */
function Theta(y) {
  y = Math.min(ELL, Math.max(0, y));
  const head = Math.min(y, ELL - y);
  // Invert F by safeguarded Newton; F is increasing and convex on [0, WMAX].
  let lo = 0, hi = WMAX, W = Math.min(WMAX, head / 4);
  for (let k = 0; k < 60; k++) {
    const r = F(W) - head;
    if (r > 0) hi = W; else lo = W;
    let next = W - r / dF(W);
    if (!(next > lo && next < hi)) next = (lo + hi) / 2;
    if (Math.abs(next - W) <= 1e-17) { W = next; break; }
    W = next;
  }
  const th = 4 * Math.asin(Math.min(1, W * W));
  return y <= ELL / 2 ? th : TWO_PI - th;
}

// ---------------------------------------------------------------- domain
function wrap(x, L) {
  if (!Number.isFinite(x)) throw new Error('coordinates must be finite');
  let r = x - L * Math.floor(x / L);
  if (r >= L) r = 0;
  if (r < 0) r = 0;
  return r;
}
const remainder = (x, L) => { const r = x - L * Math.floor(x / L); return r >= L ? r - L : r; };

// ---------------------------------------------------------------- polygonal flux
class DiscreteFlux {
  constructor(f, grid) {
    for (let i = 1; i < grid.length; i++) if (!(grid[i] > grid[i - 1])) throw new Error('u_grid must be strictly increasing');
    this.u = Float64Array.from(grid);
    this.fv = this.u.map(f);
  }
  /** Nearest node; ties choose the lower node; no clipping. */
  stateIndex(v) {
    const u = this.u, n = u.length;
    if (!(v >= u[0] && v <= u[n - 1])) throw new Error('State outside discretised flux range');
    let lo = 0, hi = n;                          // searchsorted left
    while (lo < hi) { const m = (lo + hi) >> 1; if (u[m] < v) lo = m + 1; else hi = m; }
    const H = Math.min(n - 1, Math.max(1, lo)), Lo = H - 1;
    return v - u[Lo] <= u[H] - v ? Lo : H;
  }
}

// Collinearity allowance as in fronttrack.riemann.
const COLLINEAR = 16 * EPS;
/** Waves [iL, iR, speed] in spatial order from the entropy envelope of the polygonal flux. */
function solveRiemann(iL, iR, flux) {
  if (iL === iR) return [];
  const side = iL < iR ? 1 : -1, S = flux.u, V = flux.fv;
  const uScale = Math.max(Math.abs(S[0]), Math.abs(S[S.length - 1]));
  const hull = [];
  for (let c = Math.min(iL, iR); c <= Math.max(iL, iR); c++) {
    while (hull.length >= 2) {
      const a = hull[hull.length - 2], b = hull[hull.length - 1];
      const rise = V[c] - V[a], run = S[c] - S[a];
      const gap = (V[b] - V[a]) - rise * ((S[b] - S[a]) / run);
      const scale = Math.max(Math.abs(V[a]), Math.abs(V[b]), Math.abs(V[c])) + Math.abs(rise / run) * uScale;
      if (side * gap < -COLLINEAR * scale) break;
      hull.pop();
    }
    hull.push(c);
  }
  const speeds = [];
  for (let k = 0; k + 1 < hull.length; k++) { const a = hull[k], b = hull[k + 1]; speeds.push((V[b] - V[a]) / (S[b] - S[a])); }
  if (side < 0) { hull.reverse(); speeds.reverse(); }
  const out = [];
  for (let k = 0; k + 1 < hull.length; k++) out.push([hull[k], hull[k + 1], speeds[k]]);
  return out;
}

// ---------------------------------------------------------------- seam policies
// policy(time, iL, iR, flux) -> [a, b]: new seam traces as node indices.
function transparentPolicy(time, iL, iR, flux) {
  let a = iL, b = iL;
  for (const [l, r, s] of solveRiemann(iL, iR, flux)) {
    if (s < 0) { a = b = r; } else if (s === 0) { a = l; b = r; } else break;
  }
  return [a, b];
}
const absorbingPolicy = sonic => (time, iL, iR) => [Math.max(iL, sonic), Math.min(iR, sonic)];

// ---------------------------------------------------------------- seam front tracker
const Front = (x, iL, iR, speed) => ({ x, iL, iR, speed });

/** Cyclic front tracking on R/(ℓZ) with a pinned seam at the origin (SeamFrontTracker). */
class SeamTracker {
  constructor(flux, positions, states, { policy, length, positionTol = 1e-12, speedTol = 1e-12, maxEvents = 100000, recordHistory = true }) {
    const L = length;
    this.flux = flux; this.L = L; this.tol = positionTol; this.speedTol = speedTol; this.maxEvents = maxEvents;
    this.time = 0; this.eventCount = 0; this.record = recordHistory; this.segments = []; this.seamEvents = [];
    const p = positions;
    for (let i = 1; i < p.length; i++) if (!(p[i] > p[i - 1])) throw new Error('positions must be strictly increasing');
    if (p.some(x => x < 0 || x >= L)) throw new Error('positions must lie in [0, ℓ)');
    if (states.length !== (p.length || 1)) throw new Error('Need N positions and N states');
    this.constantState = states[0];
    let fronts = [];
    p.forEach((x, j) => { for (const [a, b, s] of solveRiemann(states[(j - 1 + states.length) % states.length], states[j], flux)) fronts.push(Front(x, a, b, s)); });
    // Seam traces from the initial data on either side of the origin.
    let left, right;
    if (p.length) {
      let j = 0; while (j < p.length && p[j] <= 0) j++; j -= 1;           // searchsorted right − 1
      right = states[((j % states.length) + states.length) % states.length];
      const atOrigin = p.some(x => Math.abs(x) <= this.tol);
      left = atOrigin ? states[((j - 1) % states.length + states.length) % states.length] : right;
    } else left = right = states[0];
    this.policy = policy;
    fronts = fronts.filter(f => Math.abs(wrap(f.x, L)) > this.tol);
    this.seam = Front(0, left, right, 0);
    if (fronts.length) {
      const first = fronts[0].x, sx = first + remainder(0 - first, L);
      this.seam.x = sx;
      let k = 0; while (k < fronts.length && fronts[k].x < sx) k++;
      fronts.splice(k, 0, this.seam);
    } else fronts = [this.seam];
    this.fronts = fronts;
    this._advance(0);
    this._resolveSeam();
  }
  setPolicy(policy) { this.policy = policy; this._resolveSeam(); return this; }
  get seamTraces() { const u = this.flux.u; return [u[this.seam.iL], u[this.seam.iR]]; }
  frontsWithoutSeam() { return this.fronts.filter(f => f !== this.seam); }

  _next() {
    const F = this.fronts, n = F.length; let best = Infinity, pair = -1;
    if (n < 2) return [best, pair];
    for (let i = 0; i < n; i++) {
      const l = F[i], r = F[(i + 1) % n], closing = l.speed - r.speed;
      if (closing > 0) {
        const gap = r.x - l.x + (i === n - 1 ? this.L : 0), wait = Math.max(0, gap / closing);
        if (wait < best) { best = wait; pair = i; }
      }
    }
    return [best, pair];
  }
  _advance(dt) {
    const L = this.L;
    if (this.record && dt > 0) {
      for (const f of this.fronts) {
        if (f === this.seam) continue;              // the pinned seam is never recorded
        const end = f.x + f.speed * dt, cuts = [0, dt];
        if (f.speed !== 0) {
          const lo = Math.min(f.x, end), hi = Math.max(f.x, end);
          for (let k = Math.floor(lo / L) + 1; k < Math.ceil(hi / L); k++) {
            const c = (k * L - f.x) / f.speed; if (c > 0 && c < dt) cuts.push(c);
          }
        }
        cuts.sort((a, b) => a - b);
        for (let m = 0; m + 1 < cuts.length; m++) {
          const a = cuts[m], b = cuts[m + 1], shift = Math.floor((f.x + f.speed * (a + b) / 2) / L) * L;
          this.segments.push(f.x + f.speed * a - shift, this.time + a, f.x + f.speed * b - shift, this.time + b);
        }
      }
    }
    if (!(dt >= 0) || !Number.isFinite(dt)) throw new Error('dt must be finite and nonnegative');
    for (const f of this.fronts) if (f !== this.seam) f.x += f.speed * dt;
    this.time += dt;
    if (this.fronts.length) {
      const first = this.fronts[0].x, shift = first - wrap(first, L);
      if (shift !== 0) for (const f of this.fronts) f.x -= shift;
    }
  }
  _resolveSeam(first, last) {
    const F = this.fronts, i = F.indexOf(this.seam);
    if (first === undefined) first = i;
    if (last === undefined) last = i;
    const iL = F[first].iL, iR = F[last].iR, [a, b] = this.policy(this.time, iL, iR, this.flux);
    const left = solveRiemann(iL, a, this.flux), right = solveRiemann(b, iR, this.flux);
    if (left.some(w => w[2] > this.speedTol) || right.some(w => w[2] < -this.speedTol))
      throw new Error(`seam policy emitted a wave into the seam: iL=${iL}, a=${a}, b=${b}, iR=${iR}`);
    if (!(b <= a)) throw new Error(`seam policy violates the seam condition: a=${a}, b=${b}`);
    const x = this.seam.x; this.seam.iL = a; this.seam.iR = b;
    const out = [...left.map(([l, r, s]) => Front(x, l, r, s)), this.seam, ...right.map(([l, r, s]) => Front(x, l, r, s))];
    F.splice(first, last - first + 1, ...out);
    this.seamEvents.push([this.time, ...this.seamTraces]);
  }
  _resolve(pair) {
    let F = this.fronts; const L = this.L, n = F.length, incoming = F[pair];
    // Cut the cyclic list inside its largest empty arc (first maximum, as numpy argmax).
    let start = 0, big = -Infinity;
    for (let k = 0; k < n; k++) {
      const gap = k + 1 < n ? F[k + 1].x - F[k].x : F[0].x + L - F[n - 1].x;
      if (gap > big) { big = gap; start = k; }
    }
    start = (start + 1) % n;
    if (start) {
      const head = F.slice(0, start); for (const f of head) f.x += L;
      F = this.fronts = F.slice(start).concat(head);
    }
    pair = F.indexOf(incoming);
    if (pair === n - 1) throw new Error('Cyclic collision ordering lost');
    const x = (F[pair].x + F[pair + 1].x) / 2, tol = this.tol + 16 * EPS * Math.max(L, Math.abs(x));
    let first = pair, last = pair + 1;
    while (first > 0 && Math.abs(F[first - 1].x - x) <= tol) first--;
    while (last + 1 < n && Math.abs(F[last + 1].x - x) <= tol) last++;
    let hasSeam = false; for (let k = first; k <= last; k++) if (F[k] === this.seam) hasSeam = true;
    if (hasSeam) {
      for (let k = first; k <= last; k++) F[k].x = this.seam.x;
      this._resolveSeam(first, last);
    } else {
      this.constantState = F[first].iL;
      const out = solveRiemann(F[first].iL, F[last].iR, this.flux).map(([l, r, s]) => Front(x, l, r, s));
      F.splice(first, last - first + 1, ...out);
    }
    this.eventCount++;
    this._advance(0);
  }
  run(T) {
    if (!Number.isFinite(T) || T < this.time) throw new Error('final time must be finite and at least the current time');
    for (;;) {
      const [wait, pair] = this._next(), remaining = T - this.time;
      if (pair < 0 || wait > remaining) { this._advance(remaining); this.time = T; return this; }
      if (this.eventCount >= this.maxEvents) throw new Error('Event limit reached');
      this._advance(wait); this._resolve(pair);
    }
  }
  /** Right-continuous value at y (wrapped). */
  sample(y) {
    const F = this.fronts, L = this.L; y = wrap(y, L);
    if (!F.length) return this.flux.u[this.constantState];
    const first = F[0].x, lifted = first + remainder(y - first, L);
    let lo = 0, hi = F.length;                     // searchsorted right − 1
    while (lo < hi) { const m = (lo + hi) >> 1; if (F[m].x <= lifted) lo = m + 1; else hi = m; }
    return this.flux.u[F[lo - 1].iR];
  }
  /** Exact frame mass ∫u dθ = ∫v dy of the step function. */
  integral() {
    const F = this.fronts, L = this.L, u = this.flux.u;
    if (!F.length) return L * u[this.constantState];
    let s = 0, c = 0;
    for (let i = 0; i < F.length; i++) {
      const t = ((i + 1 < F.length ? F[i + 1].x : F[0].x + L) - F[i].x) * u[F[i].iR] - c, z = s + t;
      c = (z - s) - t; s = z;
    }
    return s;
  }
}

// ---------------------------------------------------------------- playground driver
const POLICIES = ['absorbing', 'transparent'];
const DEFAULTS = { preset: 'smooth', amplitude: 1, box_start: 0.5, box_end: 0.875, cells: 256, dv: 0.02, final_time: 10, frames: 121, pixels: 400 };

function validate(c) {
  if (!['smooth', 'positive box', 'negative box'].includes(c.preset)) throw new Error('Unknown initial datum');
  if (!(c.amplitude >= 0.1 && c.amplitude <= 3) || !(c.dv >= 0.005 && c.dv <= 0.1)) throw new Error('Amplitude or flux spacing out of range');
  if (!(c.box_start >= 0 && c.box_start < c.box_end && c.box_end <= 1)) throw new Error('Box ends must satisfy 0 ≤ start < end ≤ 1');
  if (!(c.final_time >= 0.1 && c.final_time <= 30)) throw new Error('Final time must be in [0.1, 30]');
  for (const [v, lo, hi] of [[c.cells, 32, 512], [c.frames, 2, 301], [c.pixels, 32, 800]])
    if (!Number.isInteger(v) || v < lo || v > hi) throw new Error('Resolution outside supported range');
}
function validateSchedule(s, T) {
  if (!s.length || s[0][0] !== 0) throw new Error('A schedule must start at time zero');
  let prev = -1;
  for (const [t, name] of s) {
    if (!Number.isFinite(t) || !(prev < t && t <= T) || !POLICIES.includes(name)) throw new Error('Policy times must be finite, increasing and within the run');
    prev = t;
  }
}
/** Keep the past; replace this instant and all future policy choices. */
function branchSchedule(s, t, policy) {
  if (!POLICIES.includes(policy) || !Number.isFinite(t) || t < 0) throw new Error('Invalid switch');
  return [...s.filter(([u]) => u < t), [t, policy]];
}
function policyFor(name, flux) {
  if (name === 'absorbing') return absorbingPolicy(flux.stateIndex(0));
  if (name === 'transparent') return transparentPolicy;
  throw new Error('Unknown seam policy');
}
function initialData(c) {
  validate(c);
  const bound = c.preset === 'smooth' ? Math.SQRT2 * c.amplitude : c.amplitude, steps = Math.ceil(bound / c.dv);
  let nodes = []; for (let k = -steps; k <= steps; k++) nodes.push(k * c.dv);
  for (const value of [-c.amplitude, c.amplitude]) {
    let best = 0; for (let k = 1; k < nodes.length; k++) if (Math.abs(nodes[k] - value) < Math.abs(nodes[best] - value)) best = k;
    if (Math.abs(nodes[best] - value) < 1e-12) nodes[best] = value;
    else nodes = [...nodes, value].sort((a, b) => a - b);
  }
  const flux = new DiscreteFlux(v => v * v, nodes);
  let positions, values;
  if (c.preset === 'smooth') {
    positions = []; values = [];
    for (let k = 0; k < c.cells; k++) {
      positions.push(k * ELL / c.cells);
      const th = Theta(k * ELL / c.cells + ELL / (2 * c.cells));
      values.push(c.amplitude * Math.sin(th / 2) * Math.sqrt(g(th)));
    }
  } else {
    const lo = ELL * c.box_start, hi = ELL * c.box_end;
    positions = [...new Set([0, lo, hi])].sort((a, b) => a - b).filter(x => x < ELL);
    const sign = c.preset === 'negative box' ? -1 : 1;
    values = positions.map(x => (x >= lo && x < hi ? sign * c.amplitude : 0));
  }
  return { flux, positions, values };
}
function makeTracker(c, policy) {
  const { flux, positions, values } = initialData(c);
  return new SeamTracker(flux, positions, values.map(v => flux.stateIndex(v)), { policy: policyFor(policy, flux), length: ELL });
}
/** Breaks (sorted, in [0, ℓ]) and the constant v on each arc between them. */
function profile(tr) {
  const set = new Set([0, ELL / 2, ELL]); for (const f of tr.frontsWithoutSeam()) set.add(wrap(f.x, ELL));
  const br = [...set].sort((a, b) => a - b), ys = [], vs = [];
  for (let k = 0; k + 1 < br.length; k++) {
    const lo = br[k], hi = br[k + 1]; if (hi - lo < 1e-12) continue;
    ys.push(lo, hi); vs.push(tr.sample((lo + hi) / 2));
  }
  return { ys: Float64Array.from(ys), vs: Float64Array.from(vs) };
}
function linspace(a, b, n) { const step = (b - a) / (n - 1), out = []; for (let i = 0; i < n; i++) out.push(a + i * step); if (n > 1) out[n - 1] = b; return out; }

function simulate(config, schedule = [[0, 'absorbing']]) {
  const c = { ...DEFAULTS, ...config };
  validate(c); validateSchedule(schedule, c.final_time);
  const tr = makeTracker(c, schedule[0][1]);
  const times = [...new Set([...linspace(0, c.final_time, c.frames), ...schedule.map(s => s[0])])].sort((a, b) => a - b);
  const P = c.pixels, theta = new Float64Array(P), yPix = new Float64Array(P);
  for (let i = 0; i < P; i++) { theta[i] = (i + 0.5) * TWO_PI / P; yPix[i] = Y(theta[i]); }
  const v = new Float64Array(times.length * P), traces = [], mass = [], profiles = [], policies = [];
  let idx = 0;
  times.forEach((t, f) => {
    while (idx + 1 < schedule.length && schedule[idx + 1][0] <= t) {
      idx++; tr.run(schedule[idx][0]); tr.setPolicy(policyFor(schedule[idx][1], tr.flux));
    }
    tr.run(t);
    for (let i = 0; i < P; i++) v[f * P + i] = tr.sample(yPix[i]);
    traces.push(tr.seamTraces); mass.push(tr.integral()); profiles.push(profile(tr)); policies.push(schedule[idx][1]);
  });
  let bound = 0; for (let i = 0; i < P; i++) bound = Math.max(bound, Math.abs(v[i]));
  return { config: c, times, theta, v, traces, mass, profiles, policies, segments: Float64Array.from(tr.segments),
           schedule: schedule.map(s => [...s]), bound, events: tr.eventCount };
}

const api = { TWO_PI, ELL, g, Y, Theta, DiscreteFlux, solveRiemann, transparentPolicy, absorbingPolicy, SeamTracker,
              POLICIES, DEFAULTS, validate, branchSchedule, initialData, simulate };
if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.MobiusSim = api;
})(typeof self !== 'undefined' ? self : this);
