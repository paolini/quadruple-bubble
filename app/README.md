# Four-bubble sandwich

The app draws a stationary planar sandwich from four prescribed areas or
pressures, checks for self-intersections, and computes the perimeter.
Quadrangular chambers 1 and 2 sit at the top and bottom, respectively.
Triangular chambers 3 and 4 sit on the left and right.

- `sandwich-core.js` implements the Möbius chart from Section 2 and the convex potential in pressure coordinates.
- `index.html` runs the [interactive app](https://paolini.github.io/quadruple-bubble/app/).
- `sandwich-cli.js` provides a Node.js command-line interface for generating the figures in the paper.

## Command-line examples

Run these commands from the repository root.

```sh
node app/sandwich-cli.js --areas 4,3,2,1 > figura.tikz          # TikZ with exact circular arcs
node app/sandwich-cli.js --pressures 1,1,0.5,0.5 --fill --standalone -o figura.tex
node app/sandwich-cli.js --areas 1,2,3,4 --format svg -o figura.svg
node app/sandwich-cli.js --areas 1,1,1,1 --format json         # areas, pressures, arcs
node app/sandwich-cli.js --help
```

Use `--width` to set the figure width (in centimeters for TikZ, default 6).
Use `--labels '$A$,$B$,$C$,$D$'` for custom labels or `--labels none` to omit them.
Other options include `--fill`, `--no-vertices`, `--standalone`, and `--digits`.

The CLI reports areas, pressures, perimeter, and validity on standard error
and includes them as comments in TikZ output. A self-intersection raises
an error unless you pass `--allow-invalid`.

The TikZ output follows the style of the schematic figure in the paper,
with `line width=0.8pt`, `circle (1.3pt)` for triple junctions, and `$E_i$`
for chamber labels. Include the figure in LaTeX with `\input{figura.tikz}`.

## Circular digons

`digon-cli.js` draws a circular digon and a family of triangular cuts at
vertex $v$ using exact circular arcs in TikZ. See the lemma
labelled `two-side` in `quadruple_bubbles.tex`. The script maps the sector $W$ and the cuts
$D_\rho$ under $Z(w)=w/(w-q)$. The pole specified by `--pole` determines
whether the digon is bounded ($q\notin\overline W$) or unbounded ($q\in W$).

Run the following commands to reproduce the digon figures in the paper.

```sh
node app/digon-cli.js --pole -1,0.6 --width 4.6 --label-T 0.19,0.2 -o figures/digon-bounded.tikz
node app/digon-cli.js --pole 1.6,0.35 --cuts 0.3,0.6,0.8,0.92 --shade 2 --limit \
  --clip -2.4,-1.45,1.4,1.05 --label-B -2.0,0.75 --label-T -0.85,0.05 --width 2.6 \
  -o figures/digon-unbounded.tikz
```
