#!/usr/bin/env node
// Draws a circular digon B with a nested family of triangular cuts at its vertex v
// (Lemma "Triangular cuts of a circular digon"), as TikZ with exact circular arcs.
//
// Normal form: the sector W = {r e^{i phi}: r > 0, |phi| < pi/3} and its cuts
// D_rho = rho D_1, D_1 = cl(W) ∩ cl(B(1/2, sqrt(3)/2)). The digon is B = Z(W) with
//     Z(w) = w / (w - q),   so v = Z(0) = 0, v' = Z(inf) = 1, Z(q) = inf.
// The pole q = M(inf) decides the type: q outside cl(W) gives a bounded digon and
// rho_max = +inf; q in W gives an unbounded digon and a finite rho_max, where the
// third side of the cut passes through infinity (a straight line).
//
//   node app/digon-cli.js --pole -1,0.6 > bounded.tikz
//   node app/digon-cli.js --pole 1.6,0.35 > unbounded.tikz
"use strict";
const fs = require("fs");
const path = require("path");
const S = require(path.join(__dirname, "sandwich-core.js"));

const HELP = `Uso: node digon-cli.js --pole x,y [opzioni]

  --pole x,y            polo q = M(inf) nella carta: fuori dal settore chiuso W il digono è
                        limitato, dentro W è illimitato (q sul bordo di W non è ammesso)
  --cuts s1,s2,...      tagli da disegnare: frazioni in (0,1) di rho_max se finito, altrimenti
                        rho = |q| s/(1-s)/c, c = (1+sqrt 3)/2 (default 0.2,0.4,0.6,0.8)
  --shade K             indice (da 1) del taglio da campire (default 2; 0 per nessuno)
  --limit               (digono illimitato) disegna tratteggiato il taglio limite rho = rho_max
  --rotate DEG          ruota la figura (default 0: v a sinistra, v' a destra)
  --width W             larghezza in cm del digono (default 5)
  --clip x0,y0,x1,y1    rettangolo di ritaglio (coordinate prima del riscalamento a --width)
  --label-B x,y         posizione dell'etichetta $B$ (stesse coordinate di --clip)
  --label-T x,y         posizione dell'etichetta $T_\\rho$ del taglio campito
  --standalone          documento LaTeX completo, compilabile da solo
  --digits N            cifre decimali delle coordinate (default 4)
  -o FILE               scrive su FILE invece che su stdout`;

function die(msg) { console.error("errore: " + msg + "\n\n" + HELP); process.exit(2); }
function parseArgs(argv) {
  const o = { cuts: [0.2, 0.4, 0.6, 0.8], shade: 2, limit: false, rotate: 0, width: 5, standalone: false, digits: 4 };
  const vec = (s, n) => { const v = s.split(",").map(Number); if ((n && v.length !== n) || !v.every(isFinite)) die(`valore non valido: ${s}`); return v; };
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i], next = () => { if (i + 1 >= argv.length) die(`manca il valore di ${a}`); return argv[++i]; };
    if (a === "--pole") o.pole = vec(next(), 2);
    else if (a === "--cuts") o.cuts = vec(next());
    else if (a === "--shade") o.shade = +next();
    else if (a === "--limit") o.limit = true;
    else if (a === "--rotate") o.rotate = +next();
    else if (a === "--width") o.width = +next();
    else if (a === "--clip") o.clip = vec(next(), 4);
    else if (a === "--label-B") o.labelB = vec(next(), 2);
    else if (a === "--label-T") o.labelT = vec(next(), 2);
    else if (a === "--standalone") o.standalone = true;
    else if (a === "--digits") o.digits = +next();
    else if (a === "-o") o.out = next();
    else if (a === "-h" || a === "--help") { console.log(HELP); process.exit(0); }
    else die(`opzione sconosciuta: ${a}`);
  }
  if (!o.pole) die("serve --pole");
  if (!o.cuts.every((s) => s > 0 && s < 1)) die("le frazioni di --cuts devono stare in (0,1)");
  return o;
}

const o = parseArgs(process.argv.slice(2));
const C = (re, im) => ({ re, im });
const sub = (a, b) => C(a.re - b.re, a.im - b.im);
const div = (a, b) => { const d = b.re * b.re + b.im * b.im; return C((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); };
const scl = (a, s) => C(a.re * s, a.im * s);
const expi = (t) => C(Math.cos(t), Math.sin(t));
const abs = (a) => Math.hypot(a.re, a.im);

const q = C(o.pole[0], o.pole[1]);
const argq = Math.atan2(q.im, q.re);
const EPS = 1e-9;
if (abs(q) < EPS || Math.abs(Math.abs(argq) - Math.PI / 3) < EPS) die("il polo non può stare sul bordo di W");
const bounded = Math.abs(argq) > Math.PI / 3;
const c = (1 + Math.sqrt(3)) / 2; // rightmost point of D_1
// smallest rho with q in D_rho: |q - rho/2| = rho sqrt(3)/2
const rhoMax = bounded ? Infinity : -q.re + Math.sqrt(q.re * q.re + 2 * abs(q) ** 2);
const rhos = o.cuts.map((s) => (bounded ? (abs(q) * s) / (1 - s) / c : s * rhoMax));

const Z = (w) => div(w, sub(w, q));
const U = expi(Math.PI / 3), Ub = expi(-Math.PI / 3);

// physical arcs, each as three points P -> M -> Q of the plane (before scaling)
const sides = [
  [C(0, 0), Z(scl(Ub, abs(q))), C(1, 0)], // lower side: image of arg w = -pi/3
  [C(0, 0), Z(scl(U, abs(q))), C(1, 0)],  // upper side: image of arg w = +pi/3
];
const third = (rho) => [Z(scl(Ub, rho)), Z(C(rho * c, 0)), Z(scl(U, rho))];
const cut = (rho) => [ // closed boundary of T_rho: lower side, third side, upper side back to v
  [C(0, 0), Z(scl(Ub, rho / 2)), Z(scl(Ub, rho))],
  third(rho),
  [Z(scl(U, rho)), Z(scl(U, rho / 2)), C(0, 0)],
];

// ---------- output coordinates ----------
const rot = expi((o.rotate * Math.PI) / 180);
const R = (z) => C(z.re * rot.re - z.im * rot.im, z.re * rot.im + z.im * rot.re);
// width of the digon (its sides only), sampled
let x0 = Infinity, x1 = -Infinity;
for (const [P, M, Q] of sides) {
  const a = S.arcData(P, M, Q);
  const pts = a.straight ? [P, Q] : Array.from({ length: 721 }, (_, j) => {
    const tP = Math.atan2(P.im - a.center.im, P.re - a.center.re) + (a.ccw ? 1 : -1) * a.alpha * j / 720;
    return C(a.center.re + a.radius * Math.cos(tP), a.center.im + a.radius * Math.sin(tP));
  });
  for (const p of pts.map(R)) { x0 = Math.min(x0, p.re); x1 = Math.max(x1, p.re); }
}
const sc = o.width / (x1 - x0);
const T = (z) => scl(R(z), sc);

const n = (x) => (+x.toFixed(o.digits)).toString();
const pt = (p) => `(${n(p.re)},${n(p.im)})`;
const deg = (r) => (r * 180) / Math.PI;
// path continuation along the arc P -> M -> Q (output coordinates), starting at P
function seg([P0, M0, Q0]) {
  const P = T(P0), M = T(M0), Q = T(Q0);
  const a = S.arcData(P, M, Q);
  if (a.straight) return ` -- ${pt(Q)}`;
  const a0 = deg(Math.atan2(P.im - a.center.im, P.re - a.center.re));
  return ` arc[start angle=${n(a0)}, end angle=${n(a0 + (a.ccw ? 1 : -1) * deg(a.alpha))}, radius=${n(a.radius)}]`;
}
const curv = ([P, M, Q]) => { const a = S.arcData(P, M, Q); return a.straight ? 0 : a.curv; };

const fmt = (x) => (+x).toPrecision(8);
const info = [
  `polo q = M(inf) = ${fmt(q.re)} ${q.im < 0 ? "-" : "+"} ${fmt(Math.abs(q.im))} i: digono ${bounded ? "limitato" : "illimitato"}`,
  `rho_max = ${bounded ? "+inf" : fmt(rhoMax)}`,
  `tagli rho = ${rhos.map(fmt).join(", ")}`,
  `curvatura del terzo lato (positiva se T_rho è convesso da quel lato): ${rhos.map((r) => fmt(curv(third(r)))).join(", ")}`,
];
console.error(info.join("\n"));

const L = [];
L.push(`% Circular digon with triangular cuts at v (app/digon-cli.js)`);
L.push(`% Generated by: node app/digon-cli.js ${process.argv.slice(2).filter((s, i, A) => s !== "-o" && A[i - 1] !== "-o").map((s) => (/[\s$\\]/.test(s) ? `'${s}'` : s)).join(" ")}`);
for (const s of info) L.push("% " + s);
if (o.standalone) L.push("\\documentclass[tikz]{standalone}", "\\begin{document}");
L.push(`\\begin{tikzpicture}[line width=0.8pt, line join=round]`);
if (o.clip) {
  const a = T(C(o.clip[0], o.clip[1])), b = T(C(o.clip[2], o.clip[3]));
  L.push(`  \\clip ${pt(C(Math.min(a.re, b.re), Math.min(a.im, b.im)))} rectangle ${pt(C(Math.max(a.re, b.re), Math.max(a.im, b.im)))};`);
}
const shaded = o.shade >= 1 && o.shade <= rhos.length ? rhos[o.shade - 1] : null;
if (shaded !== null) L.push(`  \\fill[black!12] (0,0)${cut(shaded).map(seg).join("")} -- cycle;`);
for (const r of rhos) {
  const t = third(r);
  L.push(`  \\draw[line width=0.5pt] ${pt(T(t[0]))}${seg(t)}; % third side, rho = ${fmt(r)}`);
}
if (o.limit && !bounded) {
  // rho = rho_max: the third side is the line through its endpoints, minus the segment between them
  const [P, , Q] = third(rhoMax).map(T);
  const d = sub(Q, P), u = scl(d, 1 / abs(d)), far = 100;
  L.push(`  \\draw[line width=0.5pt, dashed] ${pt(P)} -- ${pt(sub(P, scl(u, far)))} ${pt(Q)} -- ${pt(C(Q.re + far * u.re, Q.im + far * u.im))}; % rho = rho_max`);
}
for (const [k, s] of sides.entries()) L.push(`  \\draw ${pt(T(s[0]))}${seg(s)}; % ${k ? "upper" : "lower"} side`);
const v = T(C(0, 0)), v1 = T(C(1, 0));
L.push(`  \\fill ${pt(v)} circle (1.3pt);`, `  \\fill ${pt(v1)} circle (1.3pt);`);
// vertex labels on the side opposite to B: B leaves v in direction Z'(0) = -1/q and
// reaches v' from direction q
const away = (dir) => { const d = R(dir); return n(deg(Math.atan2(-d.im, -d.re))); };
L.push(`  \\node[inner sep=0pt, label={[label distance=2pt]${away(div(C(-1, 0), q))}:$v$}] at ${pt(v)} {};`);
L.push(`  \\node[inner sep=0pt, label={[label distance=2pt]${away(q)}:$v'$}] at ${pt(v1)} {};`);
if (shaded !== null) {
  const p = o.labelT ? T(C(o.labelT[0], o.labelT[1])) : T(Z(C(0.62 * shaded, 0)));
  L.push(`  \\node at ${pt(p)} {$T_\\rho$};`);
}
const pB = o.labelB ? T(C(o.labelB[0], o.labelB[1])) : T(Z(C(bounded ? 2.5 * abs(q) : 0.5 * rhoMax * c, 0)));
L.push(`  \\node at ${pt(pB)} {$B$};`);
L.push(`\\end{tikzpicture}`);
if (o.standalone) L.push("\\end{document}");
const out = L.join("\n") + "\n";
if (o.out) fs.writeFileSync(o.out, out); else process.stdout.write(out);
