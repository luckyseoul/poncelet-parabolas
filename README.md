# Two conjectures and seven challenges on Poncelet parabolas

Research note, version 2, 27 December 2026 (version 1: 17 December 2026) · [PDF](poncelet-parabolas.pdf) · [LaTeX source](poncelet-parabolas.tex) · [What changed](CHANGES.md)

**Draft. The proofs have not been peer reviewed.**

**Standalone correction, 29 December 2026** · [Eight-page PDF](notes/directrix/directrix-theorem.pdf) · [LaTeX and verification scripts](notes/directrix/)

The correction proves that the directrices envelop a parabola focused at the incenter. For nonconcentric circles the cusps trace a sextic. An exact counterexample disproves the proposed two-ellipse porism on page 9 of Odehnal and Reznik.

**Corrected porism.** Replace the outer ellipse with the traced cusp oval. For a centered, aligned inner ellipse, one enclosing Steiner deltoid with three tangencies forces a unique placement from every starting cusp. Pages 5–7 give the construction, uniqueness proof and a counterexample if two additional crossings are allowed. The [verification script](notes/directrix/check_sextic_porism.py) checks the algebra.

**Rotated, off-center ellipse.** Page 8 shows that dropping both restrictions breaks the converse even with three internal tangencies. On $S(q)=3q-q^3/2$, the cusp $5/2$ works and $-5/2$ is impossible. The [exact verifier](notes/directrix/check_rotated_porism.py) checks the contacts and both cusp-radius bounds.

## Credit

The two conjectures and seven challenges answered here were posed by Dan Reznik and Ronaldo Garcia in *Poncelet parabola pirouettes* (International Journal of Geometry, 2023; arXiv:2110.06356). The vertex formula that drives every proof is from Ronaldo A. Garcia and Liliana G. Gheorghe, *Poncelet pairs via isogonal conjugacy* (Aequationes Mathematicae, 2026). The focus line in Challenges 3 and 4 follows Boris Odehnal and Dan Reznik, *Circumparabolas in Chapple's porism* (ICGG 2022). The same vertex formula appears in Garcia, Helman and Reznik (arXiv:2409.19464), and the winding argument uses the Blaschke-product view of Daepp, Gorkin and Mortini (Amer. Math. Monthly, 2002). This note completes the last elements of their work.

## The question in plain words

Draw a circle and an ellipse inside it. Start at any point of the circle, draw a line that just touches the ellipse, and keep going until you hit the circle again. Do this three times. For the right ellipse you land back where you started, and then (Poncelet's porism) you land back from *every* starting point. So one circle and one ellipse carry a whole family of triangles that slide around between them.

![Four triangles from one family](figures/fig0_triangle_family.png)

Each triangle carries classical companions: Simson lines, parabolas through its corners, parabolas touching its sides. Reznik and Garcia watched these companions as the triangle slides, saw them trace surprisingly tidy curves, and asked for proofs. This note gives them.

## What was found

- **Conjecture 1.** Fix a point *p* on the circle. Its Simson lines, one for each triangle of the family, all pass through one point *W* = (*S* + *p* − *P*/*p*)/2, where *S* and *P* are the sum and product of the ellipse's foci. As *p* moves, *W* traces an ellipse with the same center as the inner ellipse and semiaxes (1 ± |*P*|)/2.
- **Conjecture 2.** Fix a tangent line to the circle. Each triangle has one parabola through its corners that corresponds to that tangent (its isogonal image). The directrices of all these parabolas touch one fixed parabola, given by an explicit equation.
- **Challenge 5.** That fixed parabola has focus *F*\* = *M* + (*f* − *g*)² *p* / (2(*p* − *f*)(*p* − *g*)). As the tangent point moves, *F*\* stays put when the ellipse is a circle, traces a circle when one focus sits at the center, and traces an irreducible quartic otherwise.
- **Challenges 3 and 4.** For triangles around a circle (the bicentric family), the envelope of the focus lines and the trail of their meeting points with the tangents are both rational curves of degree six. When the two circles share a center, the envelope is a circle of radius 7/8.
- **Challenge 6.** For a fixed tangent point, the perspectors of the circumparabolas sweep a conic. Its center moves along a smooth oval of a rational quartic in the bicentric and MacBeath families, and along an ellipse in the Brocard family.
- **Challenges 1, 2 and 7.** For triangles inside an ellipse around a half-size copy of it, the inparabola directrices all pass through one point and their foci lie on one circle, whose center traces an ellipse. The isotomic circumparabola directrices touch one parabola whose focus traces a concentric ellipse.
- **Challenge 1, Simson lines (new in version 2).** The Simson lines of those inparabolas envelop a Steiner deltoid: a three-cusped curve of class three and degree four, with center *z*₀ = *Ap* − (*a*² + *b*²)*d*₀/4 − (*a*² − *b*²)*d̄*₀/8 and inradius (*a*² − *b*²)|*d*₀|/8, where *d*₀ = *A*⁻ᵀ*p*. Its center traces a concentric conic as *p* moves, and the deltoid shrinks to a point when the ellipses are circles.

![Simson lines through W, and directrices touching one parabola](figures/fig1_simson_directrix.png)

Left: every gray Simson line of *p* passes through *W*; as *p* moves, *W* runs along the red ellipse, which shares its center *M* with the green inner ellipse. Right: the gray directrices all touch the red parabola, with focus *F*\*.

![Centers of the perspector conics](figures/fig2_perspector_centres.png)

For each tangent point, the gray conic is swept by the perspectors and the green dot is its center. The red curve is the path of those centers: a quartic oval in the first two families and an ellipse in the Brocard family.

![Simson lines enveloping a deltoid](figures/fig3_simson_deltoid.png)

Homothetic family: the gray Simson lines of the inparabolas with Brianchon point *Ap* envelop the red deltoid centered at *z*₀.

### How the proofs run

```mermaid
flowchart LR
  A["triangle from one number λ:<br/>a+b+c = S + λP̄,<br/>ab+bc+ca = P + λS̄"] --> B["write each Simson line,<br/>parabola or perspector<br/>as a formula in λ"]
  B --> C["eliminate λ:<br/>an explicit curve"]
  C --> D["exact algebra checks<br/>its degree and shape"]
```

## Review notes

Version 2 adds Theorem 7 (the deltoid) and applies the reference amendments of 19 December; no version 1 result changed. Every formula, sign and degree in the uploaded draft was reproduced: numerically to about 10⁻⁹ or better over many triangles and tangent points, and exactly with computer algebra for the degrees (6, 6, 4 and 4). No mathematical errors were found. Changes are listed in [CHANGES.md](CHANGES.md).

## Files

| Path | Contents |
|---|---|
| `poncelet-parabolas.pdf` / `.tex` | the note |
| `figures/` | the figures, `make_figures.py` and its helper `geom.py`, and `fig3_simson_deltoid.py` |
| `scripts/common.py` | shared geometry helpers |
| `scripts/c1_setup_conj1.py` | the triangle parameter and Conjecture 1 |
| `scripts/c2_conj2_ch5.py` | Conjecture 2 and Challenge 5 |
| `scripts/c3_ch3_ch4.py`, `scripts/c3b_degrees_exact.py` | Challenges 3 and 4, with exact degrees |
| `scripts/c4_ch6.py`, `scripts/c4b_ch6_degree.py`, `scripts/c5_brocard.py` | Challenge 6 in the three families |
| `scripts/c6_homothetic.py` | Challenges 1, 2 and 7 |
| `scripts/c7_intermediate.py` | every intermediate formula |
| `scripts/c8_ch1_deltoid.py` | Challenge 1, Simson-line deltoid (Theorem 7) |
| `scripts/out/` | the output of each script |
| `CHANGES.md` | version 2 changes, and changes from the uploaded draft |
| `SHA256SUMS` | checksums of the files above |

## Running the checks

Python 3.10 or later.

```
pip install numpy sympy matplotlib
cd scripts
for f in c1_setup_conj1 c2_conj2_ch5 c3_ch3_ch4 c3b_degrees_exact c4_ch6 c4b_ch6_degree c5_brocard c6_homothetic c7_intermediate c8_ch1_deltoid; do python3 $f.py; done
```


## Cite

Nicholas Perry, *Two conjectures and seven challenges on Poncelet parabolas*, research note, 2026. DOI: [10.5281/zenodo.25391703](https://doi.org/10.5281/zenodo.25391703). See `CITATION.cff`.
