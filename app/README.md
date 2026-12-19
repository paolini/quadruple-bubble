# Sandwich a quattro bolle

Disegna il sandwich stazionario planare (camere 1 e 2 quadrangolari sopra e sotto,
3 e 4 triangolari a sinistra e a destra) date le quattro aree o le quattro pressioni,
controlla le autointersezioni e calcola il perimetro.

- `sandwich-core.js`: calcolo (carta di Möbius della Sez. 2, potenziale convesso nelle pressioni).
- `index.html`: applicazione interattiva, online su <https://paolini.github.io/quadruple-bubble/app/>.
- `sandwich-cli.js`: riga di comando (Node.js), per le figure dell'articolo.

## Riga di comando

```
node app/sandwich-cli.js --areas 4,3,2,1 > figura.tikz          # TikZ con archi esatti
node app/sandwich-cli.js --pressures 1,1,0.5,0.5 --fill --standalone -o figura.tex
node app/sandwich-cli.js --areas 1,2,3,4 --format svg -o figura.svg
node app/sandwich-cli.js --areas 1,1,1,1 --format json         # aree, pressioni, archi
node app/sandwich-cli.js --help
```

Opzioni principali: `--width` (cm in TikZ, default 6), `--labels '$A$,$B$,$C$,$D$'` o `none`,
`--fill`, `--no-vertices`, `--standalone`, `--digits`, `--allow-invalid`.
Aree, pressioni, perimetro e validità vengono stampati su stderr e, nel TikZ, come commenti.
Una configurazione con autointersezioni dà errore, a meno di `--allow-invalid`.

Il TikZ usa lo stile della figura schematica del paper (`line width=0.8pt`, punti tripli
`circle (1.3pt)`, etichette `$E_i$`) e si include con `\input{figura.tikz}`.

## Digoni circolari

`digon-cli.js` disegna (TikZ, archi esatti) un digono circolare con una famiglia di tagli
triangolari al vertice $v$ (lemma *Triangular cuts of a circular digon*), come immagine del
settore $W$ e dei tagli $D_\rho$ tramite $Z(w)=w/(w-q)$; il polo `--pole q` decide se il
digono è limitato ($q\notin\overline W$) o illimitato ($q\in W$). Le figure dell'articolo:

```
node app/digon-cli.js --pole -1,0.6 --width 4.6 --label-T 0.19,0.2 -o figures/digon-bounded.tikz
node app/digon-cli.js --pole 1.6,0.35 --cuts 0.3,0.6,0.8,0.92 --shade 2 --limit \
  --clip -2.4,-1.45,1.4,1.05 --label-B -2.0,0.75 --label-T -0.85,0.05 --width 2.6 \
  -o figures/digon-unbounded.tikz
```
