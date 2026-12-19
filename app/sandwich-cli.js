#!/usr/bin/env node
// Command-line front end of sandwich-core.js: draws a stationary sandwich four-bubble
// as TikZ (exact circular arcs), SVG or JSON.
//
//   node app/sandwich-cli.js --areas 4,3,2,1 > fig.tikz
//   node app/sandwich-cli.js --pressures 1,1,0.5,0.5 --format svg -o fig.svg
//
// Chambers: 1 upper and 2 lower quadrangular, 3 left and 4 right triangular.
"use strict";
const fs = require("fs");
const path = require("path");
const S = require(path.join(__dirname, "sandwich-core.js"));

const HELP = `Uso: node sandwich-cli.js (--areas a1,a2,a3,a4 | --pressures p1,p2,p3,p4) [opzioni]

  --areas a1,a2,a3,a4      aree delle camere (1,2 quadrangolari sopra/sotto, 3,4 triangolari sin/des)
  --pressures p1,...,p4    pressioni (p0 = 0); costruzione esplicita
  --format tikz|svg|json   formato di uscita (default tikz)
  --width W                larghezza della figura: cm per tikz (default 6), px per svg (default 600)
  --labels L1,L2,L3,L4     etichette delle camere (default $E_1$,...,$E_4$ in tikz, 1..4 in svg); "none" per nessuna
  --exterior L             (tikz, svg) etichetta della camera esterna, a destra del cluster (es. '$E_0$')
  --fill                   colora le camere
  --no-vertices            non disegnare i punti tripli
  --standalone             (tikz) documento LaTeX completo, compilabile da solo
  --digits N               cifre decimali delle coordinate (default 4)
  --allow-invalid          disegna anche le configurazioni con autointersezioni (default: errore)
  -o FILE                  scrive su FILE invece che su stdout

Su stderr vengono stampati aree, pressioni, perimetro e validità.`;

function parseArgs(argv) {
  const o = { format: "tikz", fill: false, vertices: true, standalone: false, digits: 4, allowInvalid: false };
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i], next = () => { if (i + 1 >= argv.length) die(`manca il valore di ${a}`); return argv[++i]; };
    const vec = (s) => { const v = s.split(",").map(Number); if (v.length !== 4 || !v.every(isFinite)) die(`servono quattro numeri: ${s}`); return v; };
    if (a === "--areas") o.areas = vec(next());
    else if (a === "--pressures") o.pressures = vec(next());
    else if (a === "--format") o.format = next();
    else if (a === "--width") o.width = +next();
    else if (a === "--labels") { const s = next(); o.labels = s === "none" ? null : s.split(","); }
    else if (a === "--fill") o.fill = true;
    else if (a === "--exterior") o.exterior = next();
    else if (a === "--no-vertices") o.vertices = false;
    else if (a === "--standalone") o.standalone = true;
    else if (a === "--digits") o.digits = +next();
    else if (a === "--allow-invalid") o.allowInvalid = true;
    else if (a === "-o") o.out = next();
    else if (a === "-h" || a === "--help") { console.log(HELP); process.exit(0); }
    else die(`opzione sconosciuta: ${a}`);
  }
  if (!o.areas === !o.pressures) die("serve esattamente una tra --areas e --pressures");
  if (!["tikz", "svg", "json"].includes(o.format)) die(`formato sconosciuto: ${o.format}`);
  return o;
}
function die(msg) { console.error("errore: " + msg + "\n\n" + HELP); process.exit(2); }

const o = parseArgs(process.argv.slice(2));
let res;
if (o.pressures) {
  if (!o.pressures.every((p) => p > 0)) { console.error("errore: tutte le pressioni devono essere positive (altrimenti una camera è illimitata)"); process.exit(1); }
  res = S.computeFromPressures(o.pressures, 96);
} else {
  if (!o.areas.every((a) => a > 0)) die("tutte le aree devono essere positive");
  res = S.compute(o.areas, null, 96);
}
if (!res.ok) { console.error("errore: nessuna configurazione stazionaria trovata"); process.exit(1); }

const v = res.validity;
const fmt = (x) => (+x).toPrecision(10);
const info = [
  `aree      ${[1, 2, 3, 4].map((i) => fmt(res.areas[i])).join("  ")}`,
  `pressioni ${[1, 2, 3, 4].map((i) => fmt(res.pressures[i])).join("  ")}`,
  `perimetro ${fmt(res.perimeter)}   (2 sum p_i a_i = ${fmt(res.virial)})`,
  `carta     theta=${fmt(res.theta)} lambda=${fmt(res.lam)} mu=${fmt(res.mu)} kappa=${fmt(res.kappa)}`,
  `valida    ${v.valid ? "sì" : "NO: " + [...v.chart.filter((c) => !c.ok).map((c) => c.text), ...v.crossings.map((c) => "archi " + c.join("/") + " si intersecano")].join("; ")}`,
];
console.error(info.join("\n"));
if (!v.valid && !o.allowInvalid) { console.error("errore: configurazione non valida (usa --allow-invalid per disegnarla comunque)"); process.exit(1); }

// ---------- geometry in output coordinates ----------
let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
for (const e of Object.values(res.edges)) for (const p of e.pts) { x0 = Math.min(x0, p.re); x1 = Math.max(x1, p.re); y0 = Math.min(y0, p.im); y1 = Math.max(y1, p.im); }
const width = o.width || (o.format === "svg" ? 600 : 6);
const sc = width / (x1 - x0);
const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
const T = (z) => ({ re: sc * (z.re - cx), im: sc * (z.im - cy) });

// oriented arc of an edge (dir = -1 reverses it), in output coordinates
function arc(e, dir) {
  const d = res.edges[e];
  let P = T(d.P), Q = T(d.Q);
  const M = T(d.M);
  if (dir < 0) [P, Q] = [Q, P];
  const a = S.arcData(P, M, Q);
  return { P, Q, M, a };
}
// area centroid of a chamber from the sampled curves (for labels)
function centroid(k) {
  const pts = [];
  for (const [e, d] of res.cycles[k]) { const q = res.edges[e].pts.map(T); pts.push(...(d > 0 ? q : q.reverse())); }
  let A = 0, gx = 0, gy = 0;
  for (let j = 0; j < pts.length; j++) { const p = pts[j], q = pts[(j + 1) % pts.length], c = p.re * q.im - q.re * p.im; A += c; gx += (p.re + q.re) * c; gy += (p.im + q.im) * c; }
  return { re: gx / (3 * A), im: gy / (3 * A) };
}
const vertices = () => {
  const m = new Map();
  for (const e of Object.values(res.edges)) for (const p of [e.P, e.Q]) m.set(p.re.toFixed(9) + "," + p.im.toFixed(9), T(p));
  return [...m.values()];
};
const ORDER = ["12", "01", "20", "31", "32", "30", "41", "42", "40"];
const COLORS = { 1: "#9fd3f0", 2: "#b9e8c9", 3: "#ffd59a", 4: "#e3c4f5" };

let out;
if (o.format === "json") {
  out = JSON.stringify({
    areas: res.areas, pressures: res.pressures, perimeter: res.perimeter, chart: { theta: res.theta, lambda: res.lam, mu: res.mu, kappa: res.kappa },
    valid: v.valid,
    edges: Object.fromEntries(ORDER.map((e) => {
      const d = res.edges[e], { a } = arc(e, 1);
      return [e, { chambers: d.labels, length: d.length, P: [d.P.re, d.P.im], Q: [d.Q.re, d.Q.im], curvature: a.straight ? 0 : 1 / d.radius }];
    })),
  }, null, 2) + "\n";
} else if (o.format === "tikz") {
  const n = (x) => (+x.toFixed(o.digits)).toString();
  const pt = (p) => `(${n(p.re)},${n(p.im)})`;
  const deg = (r) => (r * 180) / Math.PI;
  // continuation of a path along an oriented arc, starting at its first point
  const seg = (e, dir) => {
    const { P, Q, a } = arc(e, dir);
    if (a.straight) return ` -- ${pt(Q)}`;
    const a0 = deg(Math.atan2(P.im - a.center.im, P.re - a.center.re));
    const a1 = a0 + (a.ccw ? 1 : -1) * deg(a.alpha);
    return ` arc[start angle=${n(a0)}, end angle=${n(a1)}, radius=${n(a.radius)}]`;
  };
  const L = [];
  L.push(`% Stationary sandwich four-bubble (app/sandwich-cli.js)`);
  for (const s of info) L.push("% " + s);
  if (o.standalone) L.push("\\documentclass[tikz]{standalone}", "\\begin{document}");
  L.push(`\\begin{tikzpicture}[line width=0.8pt, line join=round]`);
  if (o.fill) for (const k of [1, 2, 3, 4]) {
    const cyc = res.cycles[k];
    const start = arc(cyc[0][0], cyc[0][1]).P;
    L.push(`  \\fill[fill=chamber${k}] ${pt(start)}${cyc.map(([e, d]) => seg(e, d)).join("")} -- cycle;`);
  }
  for (const e of ORDER) { const { P } = arc(e, 1); L.push(`  \\draw ${pt(P)}${seg(e, 1)}; % ${e[0]}-${e[1] === "0" ? "exterior" : e[1]}`); }
  if (o.vertices) for (const p of vertices()) L.push(`  \\fill ${pt(p)} circle (1.3pt);`);
  const labels = o.labels === undefined ? [1, 2, 3, 4].map((i) => `$E_${i}$`) : o.labels;
  if (labels) for (const k of [1, 2, 3, 4]) L.push(`  \\node at ${pt(centroid(k))} {${labels[k - 1]}};`);
  if (o.exterior) L.push(`  \\node[anchor=west] at (${n(sc * (x1 - cx) + 0.15)},0) {${o.exterior}};`);
  L.push(`\\end{tikzpicture}`);
  if (o.fill) L.splice(L.findIndex((s) => s.startsWith("\\begin{tikzpicture}")), 0, ...[1, 2, 3, 4].map((k) => `\\definecolor{chamber${k}}{HTML}{${COLORS[k].slice(1).toUpperCase()}}`));
  if (o.standalone) L.push("\\end{document}");
  out = L.join("\n") + "\n";
} else {
  const pad = 12, W = width + 2 * pad, H = sc * (y1 - y0) + 2 * pad;
  const X = (p) => (W / 2 + p.re).toFixed(2), Y = (p) => (H / 2 - p.im).toFixed(2);
  const seg = (e, dir) => {
    const { Q, a } = arc(e, dir);
    if (a.straight) return ` L ${X(Q)} ${Y(Q)}`;
    // y is flipped in SVG: a ccw arc becomes clockwise (sweep-flag 0)
    return ` A ${a.radius.toFixed(2)} ${a.radius.toFixed(2)} 0 ${a.alpha > Math.PI ? 1 : 0} ${a.ccw ? 0 : 1} ${X(Q)} ${Y(Q)}`;
  };
  const L = [`<svg xmlns="http://www.w3.org/2000/svg" width="${W.toFixed(0)}" height="${H.toFixed(0)}" viewBox="0 0 ${W.toFixed(2)} ${H.toFixed(2)}">`];
  L.push(`<!-- ${info.join(" | ")} -->`);
  if (o.fill) for (const k of [1, 2, 3, 4]) {
    const cyc = res.cycles[k], s0 = arc(cyc[0][0], cyc[0][1]).P;
    L.push(`<path d="M ${X(s0)} ${Y(s0)}${cyc.map(([e, d]) => seg(e, d)).join("")} Z" fill="${COLORS[k]}"/>`);
  }
  for (const e of ORDER) { const { P } = arc(e, 1); L.push(`<path d="M ${X(P)} ${Y(P)}${seg(e, 1)}" fill="none" stroke="#000" stroke-width="1.6"/>`); }
  if (o.vertices) for (const p of vertices()) L.push(`<circle cx="${X(p)}" cy="${Y(p)}" r="2.6"/>`);
  const labels = o.labels === undefined ? ["1", "2", "3", "4"] : o.labels;
  if (o.exterior) L.push(`<text x="${(W - pad + 4).toFixed(2)}" y="${(H / 2).toFixed(2)}" dominant-baseline="central" font-family="serif" font-size="16">${o.exterior}</text>`);
  if (labels) for (const k of [1, 2, 3, 4]) { const c = centroid(k); L.push(`<text x="${X(c)}" y="${Y(c)}" text-anchor="middle" dominant-baseline="central" font-family="serif" font-size="16">${labels[k - 1]}</text>`); }
  L.push("</svg>");
  out = L.join("\n") + "\n";
}
if (o.out) fs.writeFileSync(o.out, out); else process.stdout.write(out);
