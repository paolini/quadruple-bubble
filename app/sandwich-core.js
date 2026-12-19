// Stationary planar "sandwich" four-bubble: construction from chamber areas.
//
// Chart of Sec. 2 (A Möbius chart and area bookkeeping) of
// unequal_planar_quadruple_bubbles.tex: the three rays of arguments pi/3, pi, -pi/3,
// the Reuleaux triangle R_lambda at 0 (chamber 3) and iota(R_mu), iota(z)=1/conj(z),
// at infinity (chamber 4); the physical cluster is kappa * Psi_theta of this partition,
// Psi_theta(z) = 1/(z - e^{i theta}).
//
// Chambers: 1, 2 quadrangular (sectors G_1, G_2), 3, 4 triangular.
// The construction is "formal": it is defined also outside the admissible chart domain U,
// where the drawn curves overlap; validity is checked separately.
(function (root) {
  "use strict";
  const S3 = Math.sqrt(3);
  const C = (re, im) => ({ re, im });
  const add = (a, b) => C(a.re + b.re, a.im + b.im);
  const sub = (a, b) => C(a.re - b.re, a.im - b.im);
  const mul = (a, b) => C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
  const scl = (a, s) => C(a.re * s, a.im * s);
  const inv = (a) => { const d = a.re * a.re + a.im * a.im; return C(a.re / d, -a.im / d); };
  const expi = (t) => C(Math.cos(t), Math.sin(t));
  const abs = (a) => Math.hypot(a.re, a.im);
  const iota = (z) => { const d = z.re * z.re + z.im * z.im; return C(z.re / d, z.im / d); };
  const cross = (a, b) => a.re * b.im - a.im * b.re;

  // radial function of R_1
  function g(phi) {
    const p = (((phi + Math.PI / 3) % (2 * Math.PI / 3)) + 2 * Math.PI / 3) % (2 * Math.PI / 3) - Math.PI / 3;
    const c = Math.cos(p);
    return -c / S3 + Math.sqrt(c * c / 3 + 2 / 3);
  }

  const RAY = { a: Math.PI / 3, b: Math.PI, c: -Math.PI / 3 };
  // Reuleaux side facing sector k: [start ray, end ray, direction of its midpoint]
  const SIDE = { 0: ["c", "a", 0], 1: ["a", "b", 2 * Math.PI / 3], 2: ["b", "c", -2 * Math.PI / 3] };

  // Chart edges as parametrized curves t in [0,1] -> chart point.
  function chartEdges(lam, mu) {
    const N = (r) => scl(expi(RAY[r]), lam / S3);
    const S = (r) => scl(expi(RAY[r]), S3 / mu);
    const reuleaux = (s, k) => {
      // side of R_s facing sector k, from vertex SIDE[k][0] to SIDE[k][1]
      const [r0, r1, psi] = SIDE[k];
      const opp = psi + Math.PI; // opposite vertex direction
      const ctr = scl(expi(opp), s / S3);
      // the side is the arc of radius s around ctr, angles psi -/+ pi/6
      return (t) => add(ctr, scl(expi(psi - Math.PI / 6 + t * Math.PI / 3), s));
    };
    const E = {};
    // rays: from N to S
    for (const [name, r] of [["01", "a"], ["12", "b"], ["20", "c"]]) {
      const P = N(r), Q = S(r);
      E[name] = (t) => add(P, scl(sub(Q, P), t));
    }
    // R_lambda sides, oriented counterclockwise around chamber 3
    E["30"] = reuleaux(lam, 0); E["31"] = reuleaux(lam, 1); E["32"] = reuleaux(lam, 2);
    // iota(R_mu) sides: image of the side of R_mu, from iota(start) to iota(end)
    for (const k of [0, 1, 2]) {
      const f = reuleaux(mu, k);
      E["4" + k] = (t) => iota(f(t));
    }
    // sanity: vertex endpoints
    return E;
  }

  // chamber boundaries: list of [edge, direction(+1/-1)], chamber on the left
  const CYCLES = {
    1: [["01", 1], ["41", 1], ["12", -1], ["31", -1]],
    2: [["12", 1], ["42", 1], ["20", -1], ["32", -1]],
    3: [["30", 1], ["31", 1], ["32", 1]],
    4: [["40", -1], ["42", -1], ["41", -1]],
  };
  // Check orientation of the iota(R_mu) sides: iota maps vertex on ray r of R_mu to S(r).
  // Side "4k" therefore goes S(start) -> S(end), as the Reuleaux side does.
  // Chamber 1: Na->Sa (01), Sa->Sb (41), Sb->Nb (12 reversed), Nb->Na (31 reversed).
  // Chamber 2: Nb->Sb (12), Sb->Sc (42), Sc->Nc (20 reversed), Nc->Nb (32 reversed).
  // Chamber 4: Sa->Sc (40 reversed), Sc->Sb (42 reversed), Sb->Sa (41 reversed).

  const EDGE_LABELS = { "01": [0, 1], "12": [1, 2], "20": [2, 0], "30": [3, 0], "31": [3, 1], "32": [3, 2], "40": [4, 0], "41": [4, 1], "42": [4, 2] };

  // circle through three points; returns arc data for oriented arc P -> M -> Q
  function arcData(P, M, Q) {
    const ax = P.re, ay = P.im, bx = M.re, by = M.im, cx = Q.re, cy = Q.im;
    const d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
    const chord = sub(Q, P);
    const L = abs(chord);
    const scale = Math.max(abs(sub(M, P)), abs(sub(Q, M)), L, 1e-300);
    if (Math.abs(d) < 1e-12 * scale * scale) {
      // straight segment
      return { straight: true, length: L, seg: 0, alpha: 0, radius: Infinity, curv: 0 };
    }
    const a2 = ax * ax + ay * ay, b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    const ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d;
    const uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d;
    const O = C(ux, uy);
    const r = abs(sub(P, O));
    const ang = (z) => Math.atan2(z.im - uy, z.re - ux);
    const norm = (t) => { t = t % (2 * Math.PI); return t < 0 ? t + 2 * Math.PI : t; };
    // determine sweep direction: is M on the ccw path from P to Q?
    const tP = ang(P), tM = ang(M), tQ = ang(Q);
    const ccwPQ = norm(tQ - tP), ccwPM = norm(tM - tP);
    let alpha, ccw;
    if (ccwPM < ccwPQ) { alpha = ccwPQ; ccw = true; } else { alpha = 2 * Math.PI - ccwPQ; ccw = false; }
    // M on the right of P->Q  <=> arc bulges to the right
    const side = cross(chord, sub(M, P)); // >0 : M on the left
    const segA = 0.5 * r * r * (alpha - Math.sin(alpha));
    // signed curvature w.r.t. orientation (positive = turning left = ccw)
    return { straight: false, length: r * alpha, seg: side < 0 ? segA : -segA, alpha, radius: r, center: O, ccw, curv: (ccw ? 1 : -1) / r };
  }

  // Points of the circular arc P -> M -> Q, uniformly spaced in arc length (nSamples per half
  // turn, at least nSamples in all). No center is computed, so nearly straight arcs are safe:
  // w = (z - P)/(z - Q) maps the arc to the ray through w(M); the point at fraction t of the
  // arc, of angle alpha, has |w| = sin(t alpha/2) / sin((1-t) alpha/2).
  function sampleArc(P, M, Q, nSamples) {
    const wM = mul(sub(M, P), inv(sub(M, Q)));
    const u = scl(wM, 1 / abs(wM));
    const beta = Math.abs(Math.atan2(wM.im, wM.re)); // angle P-M-Q
    const alpha = 2 * (Math.PI - beta);
    const n = Math.max(nSamples, Math.ceil(nSamples * alpha / Math.PI));
    const pts = [P];
    for (let i = 1; i < n; i++) {
      const t = i / n;
      const s = alpha < 1e-9 ? t / (1 - t) : Math.sin(t * alpha / 2) / Math.sin((1 - t) * alpha / 2);
      const w = scl(u, s);
      pts.push(mul(sub(P, mul(Q, w)), inv(sub(C(1, 0), w))));
    }
    pts.push(Q);
    return pts;
  }

  // Build the formal physical cluster for chart parameters (unit scale kappa=1).
  function build(theta, lam, mu, nSamples) {
    nSamples = nSamples || 0;
    const E = chartEdges(lam, mu);
    const pole = expi(theta);
    const Psi = (z) => inv(sub(z, pole));
    const edges = {};
    for (const name in E) {
      const f = E[name];
      const P = Psi(f(0)), M = Psi(f(0.5)), Q = Psi(f(1));
      const d = arcData(P, M, Q);
      d.P = P; d.Q = Q; d.M = M; d.name = name; d.labels = EDGE_LABELS[name];
      // minimal distance of the chart edge from the pole (to detect arcs through infinity)
      let dmin = Infinity;
      const n = Math.max(nSamples, 48);
      for (let i = 0; i <= n; i++) dmin = Math.min(dmin, abs(sub(f(i / n), pole)));
      d.poleDist = dmin;
      if (nSamples) {
        if (dmin < 1e-9) {
          // arc through infinity (invalid configuration): keep chart-uniform samples
          d.pts = [];
          for (let i = 0; i <= n; i++) d.pts.push(Psi(f(i / n)));
        } else d.pts = sampleArc(P, M, Q, nSamples);
      }
      edges[name] = d;
    }
    const areas = {};
    for (const k of [1, 2, 3, 4]) {
      let A = 0;
      for (const [e, s] of CYCLES[k]) {
        const d = edges[e];
        A += s * (0.5 * cross(d.P, d.Q) + d.seg);
      }
      areas[k] = A;
    }
    let perimeter = 0;
    for (const e in edges) perimeter += edges[e].length;
    const p = {
      1: S3 * Math.cos(theta) - Math.sin(theta),
      2: S3 * Math.cos(theta) + Math.sin(theta),
      3: 1 / lam + 2 * Math.cos(theta) / S3 - 2 * lam / 3,
      4: 1 / mu + 2 * Math.cos(theta) / S3 - 2 * mu / 3,
    };
    return { theta, lam, mu, edges, areas, perimeter, pressures: p };
  }

  // ---------- validity ----------
  function segIntersect(a, b, c, d) {
    const o = (p, q, r) => cross(sub(q, p), sub(r, p));
    const d1 = o(c, d, a), d2 = o(c, d, b), d3 = o(a, b, c), d4 = o(a, b, d);
    return ((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0));
  }

  function checkValidity(cl) {
    const { theta, lam, mu } = cl;
    const chart = [
      { ok: Math.abs(theta) < Math.PI / 3, text: "|θ| < π/3 ⇔ p₁, p₂ > 0 (il punto all'infinito sta nella camera esterna)" },
      { ok: lam * mu < 3, text: "λμ < 3 (le due decorazioni sono disgiunte: interfaccia 1–2 di lunghezza positiva)" },
      { ok: lam * g(theta) < 1, text: "λ g(θ) < 1 ⇔ p₃ > 0 (camera 3 limitata)" },
      { ok: mu * g(theta) < 1, text: "μ g(θ) < 1 ⇔ p₄ > 0 (camera 4 limitata)" },
      { ok: lam > 0 && mu > 0, text: "λ, μ > 0" },
    ];
    // geometric test on the sampled physical curves
    const names = Object.keys(cl.edges);
    const crossings = [];
    const poly = {};
    for (const n of names) {
      const d = cl.edges[n];
      poly[n] = d.pts;
    }
    let bad = false;
    for (const n of names) if (!isFinite(cl.edges[n].length) || cl.edges[n].poleDist < 1e-9) bad = true;
    if (!bad) {
      for (let i = 0; i < names.length; i++) {
        for (let j = i; j < names.length; j++) {
          const A = poly[names[i]], B = poly[names[j]];
          let found = false;
          for (let s = 0; s + 1 < A.length && !found; s++) {
            for (let t = 0; t + 1 < B.length && !found; t++) {
              if (i === j && Math.abs(s - t) <= 1) continue;
              // skip the segments touching a shared endpoint (junctions)
              if (i !== j) {
                const endA = s === 0 || s + 2 === A.length, endB = t === 0 || t + 2 === B.length;
                if (endA && endB) {
                  const pa = s === 0 ? A[0] : A[A.length - 1];
                  const pb = t === 0 ? B[0] : B[B.length - 1];
                  if (abs(sub(pa, pb)) < 1e-9 * (1 + abs(pa))) continue;
                }
              }
              if (segIntersect(A[s], A[s + 1], B[t], B[t + 1])) found = true;
            }
          }
          if (found) crossings.push([names[i], names[j]]);
        }
      }
    }
    const areasPos = [1, 2, 3, 4].every((k) => cl.areas[k] > 0);
    const chartOK = chart.every((c) => c.ok);
    const geomOK = !bad && crossings.length === 0 && areasPos;
    return { chart, chartOK, crossings, unbounded: bad, areasPos, geomOK, valid: chartOK && geomOK };
  }

  // ---------- solver ----------
  function normalize(v) { const s = v[0] + v[1] + v[2] + v[3]; return v.map((x) => x / s); }
  function areaVec(x) {
    const cl = build(x[0], Math.exp(x[1]), Math.exp(x[2]));
    const a = cl.areas;
    return [a[1], a[2], a[3], a[4]];
  }
  // formal domain: the pole e^{i theta} stays in the exterior sector, outside both decorations
  // (lambda*mu >= 3, i.e. overlapping decorations, is allowed: those are the self-intersecting ones)
  function inDomain(x) {
    const G = g(x[0]);
    return Math.abs(x[0]) < Math.PI / 3 && Math.exp(x[1]) * G < 1 && Math.exp(x[2]) * G < 1;
  }
  function residual(x, target) {
    if (!inDomain(x)) return null;
    const a = areaVec(x);
    if (!a.every(isFinite)) return null;
    // log-ratios against chamber 1... use log of normalized areas when positive, else plain ratios
    const s = a[0] + a[1] + a[2] + a[3];
    return [a[0] / s - target[0], a[1] / s - target[1], a[2] / s - target[2]];
  }
  function solve3(J, r) {
    // Gaussian elimination with pivoting
    const A = J.map((row, i) => [...row, r[i]]);
    for (let c = 0; c < 3; c++) {
      let p = c;
      for (let i = c + 1; i < 3; i++) if (Math.abs(A[i][c]) > Math.abs(A[p][c])) p = i;
      [A[c], A[p]] = [A[p], A[c]];
      if (Math.abs(A[c][c]) < 1e-300) return null;
      for (let i = c + 1; i < 3; i++) {
        const f = A[i][c] / A[c][c];
        for (let k = c; k < 4; k++) A[i][k] -= f * A[c][k];
      }
    }
    const x = [0, 0, 0];
    for (let i = 2; i >= 0; i--) {
      let s = A[i][3];
      for (let k = i + 1; k < 3; k++) s -= A[i][k] * x[k];
      x[i] = s / A[i][i];
    }
    return x;
  }
  const rnorm = (r) => Math.hypot(r[0], r[1], r[2]);

  function newton(x0, target, maxIt) {
    let x = x0.slice();
    let r = residual(x, target);
    if (!r) return null;
    for (let it = 0; it < (maxIt || 30); it++) {
      const nr = rnorm(r);
      if (nr < 1e-13) return x;
      const J = [[], [], []];
      for (let j = 0; j < 3; j++) {
        const h = 1e-7;
        const xp = x.slice(); xp[j] += h;
        const xm = x.slice(); xm[j] -= h;
        const rp = residual(xp, target), rm = residual(xm, target);
        if (!rp || !rm) return null;
        for (let i = 0; i < 3; i++) J[i][j] = (rp[i] - rm[i]) / (2 * h);
      }
      const dx = solve3(J, r);
      if (!dx || !dx.every(isFinite)) return null;
      const big = Math.max(Math.abs(dx[0]), Math.abs(dx[1]), Math.abs(dx[2]));
      let t = big > 0.3 ? 0.3 / big : 1, ok = false;
      for (let ls = 0; ls < 30; ls++) {
        const xn = [x[0] - t * dx[0], x[1] - t * dx[1], x[2] - t * dx[2]];
        const rn = residual(xn, target);
        if (rn && rnorm(rn) < nr) { x = xn; r = rn; ok = true; break; }
        t /= 2;
      }
      if (!ok) return rnorm(r) < 1e-10 ? x : null;
    }
    return rnorm(r) < 1e-10 ? x : null;
  }

  // continuation in the simplex of normalized areas, from a known configuration x0
  function continuation(x0, target, h0) {
    const b0 = normalize(areaVec(x0));
    let x = x0.slice(), t = 0, h = h0 || 0.05;
    while (t < 1) {
      const tn = Math.min(1, t + h);
      const tg = b0.map((b, i) => (1 - tn) * b + tn * target[i]);
      const xn = newton(x, tg, 25);
      if (xn) { x = xn; t = tn; h = Math.min(h * 1.5, 0.25); }
      else { h /= 2; if (h < 1e-6) return null; }
    }
    return x;
  }

  // Solve for given areas a = [a1,a2,a3,a4] (all > 0).
  function solveAreas(a, guess) {
    const target = normalize(a);
    let x = null;
    // from the previous solution (continuity while editing), then from the equal-area-like
    // reference configuration theta = 0, lambda = mu = 0.6, along a path in the area simplex
    if (guess && inDomain(guess)) x = continuation(guess, target, 1);
    if (!x) x = continuation([0, Math.log(0.6), Math.log(0.6)], target);
    if (!x) return null;
    const cl0 = build(x[0], Math.exp(x[1]), Math.exp(x[2]));
    const s0 = cl0.areas[1] + cl0.areas[2] + cl0.areas[3] + cl0.areas[4];
    const S = a[0] + a[1] + a[2] + a[3];
    const kappa = Math.sqrt(S / s0);
    if (!isFinite(kappa)) return null;
    return { x, kappa };
  }

  // ---------- pressure coordinates (Lemma pressure-domain) ----------
  // inverse of r_theta(s) = 1/s + 2cos(theta)/sqrt3 - 2s/3, strictly decreasing (0,inf) -> R
  function rInv(theta, q) {
    const c = q - 2 * Math.cos(theta) / S3;
    return (-c + Math.sqrt(c * c + 8 / 3)) / (4 / 3);
  }
  // pressures (p0 = 0) -> chart parameters. All p_i > 0 is exactly |theta| < pi/3,
  // lambda g(theta) < 1, mu g(theta) < 1, since r_theta(1/g(theta)) = 0.
  function chartFromPressures(p) {
    const [p1, p2, p3, p4] = p;
    if (!(p1 > 0 && p2 > 0 && p3 > 0 && p4 > 0)) return null;
    const theta = Math.atan(S3 * (p2 - p1) / (p1 + p2));
    const kappa = 2 * S3 * Math.cos(theta) / (p1 + p2);
    return { theta, kappa, lam: rInv(theta, kappa * p3), mu: rInv(theta, kappa * p4) };
  }
  // physical areas as functions of the pressures
  function areasOfP(p) {
    const ch = chartFromPressures(p);
    if (!ch) return null;
    const a = build(ch.theta, ch.lam, ch.mu).areas;
    const k2 = ch.kappa * ch.kappa;
    const v = [k2 * a[1], k2 * a[2], k2 * a[3], k2 * a[4]];
    return v.every(isFinite) ? v : null;
  }
  function gauss(A, b) {
    const n = b.length, M = A.map((r, i) => [...r, b[i]]);
    for (let c = 0; c < n; c++) {
      let q = c;
      for (let i = c + 1; i < n; i++) if (Math.abs(M[i][c]) > Math.abs(M[q][c])) q = i;
      [M[c], M[q]] = [M[q], M[c]];
      if (!(Math.abs(M[c][c]) > 1e-300)) return null;
      for (let i = c + 1; i < n; i++) { const f = M[i][c] / M[c][c]; for (let k = c; k <= n; k++) M[i][k] -= f * M[c][k]; }
    }
    const x = new Array(n).fill(0);
    for (let i = n - 1; i >= 0; i--) { let t = M[i][n]; for (let k = i + 1; k < n; k++) t -= M[i][k] * x[k]; x[i] = t / M[i][i]; }
    return x.every(isFinite) ? x : null;
  }
  // Areas -> pressures by minimizing the convex potential
  //   Phi(p) = P(p) + 2 sum a_i p_i,  P(p) = 2 sum p_i A_i(p),  grad P = -2 A(p),
  // whose Hessian D^2 P = H is positive definite on Omega (Thm ordered-unique).
  // Damped Newton with Armijo backtracking on Phi; gradient step if H is not positive there.
  function solvePressures(a, p0) {
    const S = a.reduce((x, y) => x + y, 0);
    let p = p0 ? p0.slice() : a.map((ai) => 1.4 / Math.sqrt(ai));
    let A = areasOfP(p);
    if (!A) return null;
    const phi = (q, B) => 2 * q.reduce((t, qi, i) => t + qi * (B[i] + a[i]), 0);
    let F = phi(p, A);
    for (let it = 0; it < 100; it++) {
      const res = A.map((Ai, i) => a[i] - Ai);
      if (Math.hypot(...res) < 1e-12 * S) return p;
      const J = [[], [], [], []];
      for (let j = 0; j < 4; j++) {
        const h = 1e-6 * p[j];
        const pp = p.slice(); pp[j] += h;
        const pm = p.slice(); pm[j] -= h;
        const Ap = areasOfP(pp), Am = areasOfP(pm);
        if (!Ap || !Am) return null;
        for (let i = 0; i < 4; i++) J[i][j] = (Ap[i] - Am[i]) / (2 * h);
      }
      const grad = res.map((r) => -2 * r); // grad Phi = 2(a - A) ... with sign: dPhi/dp = -2A + 2a
      for (let i = 0; i < 4; i++) grad[i] = -grad[i];
      let d = gauss(J, res); // Newton step for A(p) = a, i.e. H d = -grad Phi
      let slope = d ? grad.reduce((t, gi, i) => t + gi * d[i], 0) : 0;
      if (!d || !(slope < 0)) { // not a descent direction: steepest descent, scaled by p
        d = grad.map((gi, i) => -gi * p[i] * p[i]);
        slope = grad.reduce((t, gi, i) => t + gi * d[i], 0);
      }
      // keep pressures positive: at most a 50% relative change per step
      let t = 1;
      for (let i = 0; i < 4; i++) if (d[i] < 0) t = Math.min(t, 0.5 * p[i] / -d[i]);
      let ok = false;
      for (let ls = 0; ls < 50; ls++, t /= 2) {
        const q = p.map((pi, i) => pi + t * d[i]);
        const B = areasOfP(q);
        if (!B) continue;
        const Fq = phi(q, B);
        if (Fq <= F + 1e-4 * t * slope || Math.hypot(...B.map((Bi, i) => a[i] - Bi)) < 1e-12 * S) { p = q; A = B; F = Fq; ok = true; break; }
      }
      if (!ok) return Math.hypot(...res) < 1e-9 * S ? p : null;
    }
    return null;
  }

  // Everything about the cluster with chart parameters (theta, lam, mu) and scale k, with sampled
  // curves, oriented as requested: chamber 3 on the left, 4 on the right, 1 above, 2 below.
  function finish(theta, lam, mu, k, nSamples) {
    const cl = build(theta, lam, mu, nSamples || 80);
    const validity = checkValidity(cl);
    // area centroid of the sampled boundary polygon (robust also for overlapping formal pictures)
    const cent = (ch) => {
      const pts = [];
      for (const [e, s] of CYCLES[ch]) { const q = cl.edges[e].pts; pts.push(...(s > 0 ? q : q.slice().reverse())); }
      let A = 0, gx = 0, gy = 0;
      for (let j = 0; j < pts.length; j++) {
        const p = pts[j], q = pts[(j + 1) % pts.length], c = p.re * q.im - q.re * p.im;
        A += c; gx += (p.re + q.re) * c; gy += (p.im + q.im) * c;
      }
      return C(gx / (3 * A), gy / (3 * A));
    };
    const c3 = cent(3), c4 = cent(4);
    const mid = scl(add(c3, c4), 0.5);
    const dir = sub(c4, c3);
    const rot = inv(scl(dir, 1 / abs(dir))); // rotate dir to +x
    const T = (z) => mul(sub(z, mid), rot);
    const c1 = T(cent(1)), c2 = T(cent(2));
    const flip = c1.im < c2.im;
    const Tf = (z) => { const w = T(z); return scl(flip ? C(w.re, -w.im) : w, k); };
    const edges = {};
    for (const e in cl.edges) {
      const d = cl.edges[e];
      edges[e] = { name: e, labels: d.labels, length: k * d.length, radius: k * d.radius, pts: d.pts.map(Tf), P: Tf(d.P), Q: Tf(d.Q), M: Tf(d.M) };
    }
    const areas = {}, pressures = {};
    for (const i of [1, 2, 3, 4]) { areas[i] = k * k * cl.areas[i]; pressures[i] = cl.pressures[i] / k; }
    const perimeter = k * cl.perimeter;
    const virial = 2 * [1, 2, 3, 4].reduce((s, i) => s + pressures[i] * areas[i], 0);
    const p = [1, 2, 3, 4].map((i) => pressures[i]);
    return { ok: true, theta, lam, mu, kappa: k, p, edges, cycles: CYCLES, areas, pressures, perimeter, virial, validity };
  }

  // Cluster with prescribed pressures (explicit, no solving).
  function computeFromPressures(p, nSamples) {
    const ch = chartFromPressures(p);
    if (!ch) return { ok: false, reason: "pressures" };
    return finish(ch.theta, ch.lam, ch.mu, ch.kappa, nSamples);
  }

  // Cluster with prescribed areas. guess: pressure vector of a nearby solution.
  // First the convex pressure potential; if it fails (it is proved convex only on Omega),
  // continuation in the chart from the symmetric configuration.
  function compute(a, guess, nSamples) {
    let p = (guess && solvePressures(a, guess)) || solvePressures(a, null);
    if (p) { const r = computeFromPressures(p, nSamples); r.solver = "potenziale convesso nelle pressioni"; return r; }
    const sol = solveAreas(a, null);
    if (!sol) return { ok: false, reason: "solver" };
    const r = finish(sol.x[0], Math.exp(sol.x[1]), Math.exp(sol.x[2]), sol.kappa, nSamples);
    r.solver = "continuazione nella carta";
    return r;
  }

  const api = { arcData, inDomain, build, checkValidity, solveAreas, solvePressures, chartFromPressures, computeFromPressures, compute, g, CYCLES };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.Sandwich = api;
})(this);
