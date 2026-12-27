# The planar quadruple bubble problem

Source of the paper *The planar quadruple bubble problem* by
Matteo Novaga, Emanuele Paolini and Vincenzo M. Tortorelli
(Dipartimento di Matematica, Università di Pisa).

**Interactive app:** <https://paolini.github.io/quadruple-bubble/app/>

## The result

The problem asks for the least-perimeter way to enclose and separate four
regions of prescribed areas in the plane.

> **Theorem.** For any four prescribed nonnegative areas, the perimeter
> minimizer among all planar four-clusters is an ordered sandwich. It is
> unique up to Euclidean isometry, modification on null sets and
> permutation of equal-area labels.

In a *sandwich* with four positive areas, two adjacent quadrangular chambers
separate two nonadjacent triangular chambers. It is *ordered* if each
quadrangular chamber has area at least that of each triangular chamber.
When some of the areas are zero, the sandwich reduces to a standard triple
bubble, a standard double bubble or a disk. The proof therefore treats the
planar double, triple and quadruple bubble theorems together. Competitors may
have disconnected chambers.

- **Keywords:** planar clusters, quadruple bubble, perimeter minimization,
  stationary sandwich, pressure comparison
- **MSC 2020:** 49Q10, 53A10, 49Q05

## The app

The [app](https://paolini.github.io/quadruple-bubble/app/) draws the stationary
sandwich with four given areas or pressures and computes its perimeter.
See [app/README.md](app/README.md) for details and for the command-line tools
that generate the figures in the paper.

## Contents

- [quadruple_bubbles.tex](quadruple_bubbles.tex): the paper
- [figures/](figures): TikZ figures included in the paper
- [app/](app): interactive app and figure generators
- [verifiche/](verifiche): scripts that check identities and numerical bounds
  used in the paper; they do not replace the proofs

## Building the paper

Run these commands from the repository root. The figures are included
automatically.

```sh
pdflatex quadruple_bubbles.tex
pdflatex quadruple_bubbles.tex
pdflatex quadruple_bubbles.tex
```
