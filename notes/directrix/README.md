# Directrices and cusp loci in Chapple’s porism

Nicholas Perry · 29 December 2026 · [Eight-page PDF](directrix-theorem.pdf) · [LaTeX source](directrix-theorem.tex)

This standalone correction concerns [Odehnal and Reznik, *Circumparabolas in Chapple’s Porism*](https://doi.org/10.1007/978-3-031-13588-0_4). The first column refers to this correction. Citations to the paper use the author-hosted PDF. The [deposited manuscript](../../poncelet-parabolas.pdf) is unchanged.

| Note | Topic | Result |
|---|---|---|
| p. 1 | [Remark after Theorem 7, p. 11](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=11) | For each fixed pivot the directrices are exactly the tangents to a parabola focused at the incenter. Theorem 7 itself concerns vertices. |
| pp. 2–3 | [Theorem 6, equation (17), pp. 8–9](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=8) | The inner ellipse retains its three contacts per complete deltoid. For nonconcentric circles the cusps trace a rational sextic meeting the proposed outer ellipse only at the four axis intercepts. |
| p. 4 | [Proposed porism, p. 9](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=9) | For ellipses with horizontal and vertical semiaxes (25, 7) and (39, 78), a leftmost starting cusp permits three contacts. A topmost starting cusp forces a vertical gap of at least 29/7. |
| p. 5 | Corrected porism | Every point of the traced oval starts a deltoid with three smooth internal tangencies. Only the cusps meet the outer oval. |
| p. 6 | Converse and uniqueness | For a strictly nested ellipse centered at the origin with horizontal major axis, one enclosing placement forces the matching semiaxes and a unique deltoid from every starting cusp. The circular case is included. |
| p. 7 | Counterexample if additional crossings are allowed | On $C(q)=555q-147q^3$ with inner semiaxes $382,62$, the start $702i$ permits three tangencies and two crossings. No deltoid starting at $408$ has three tangencies. |
| p. 8 | Rotated, off-center ellipse | On $S(q)=3q-q^3/2$, the start $5/2$ gives three internal tangencies to the ellipse centered at $-1/2-i/4$ with semiaxes $5/4,3/4$ rotated by $45^\circ$. The opposite start $-5/2$ is impossible because its distance from the center is $\sqrt{65}/4$, below the minimum enclosing cusp radius $11/4$. |

## Construct the deltoid

Take inner semiaxes $a\ge b>0$ along the horizontal and vertical axes. Set $L=(a+b)/2$ and $\rho=(a-b)/(a+b)$. With $|s|=|q|=1$, the starting cusp and the corresponding deltoid are

$$
S(s)=L(3s-\rho s^3),\qquad D_s(q)=L[2q-s^3(\rho-q^{-2})].
$$

The next two cusps have parameters $\omega s$ and $\omega^2s$, where $\omega=e^{2\pi i/3}$. For $a=25$ and $b=7$, both $-39$ and $57i$ work on this oval. The two isolated real points of the algebraic sextic lie inside the ellipse and are excluded. When $a=b$, the outer curve is a circle.

The directrix theorem excludes the triangle through the pivot. The deltoids include limiting points at excluded vertex pivots. The exact cusp counterexample uses a nonvertex pivot and requires no limiting argument.

## Reproduce the checks

Run from the repository root with Python 3.10 or later. The reference run used Python 3.12.16, SymPy 1.14.0 and NumPy 2.3.5.

```sh
python3 -m pip install sympy numpy
python3 notes/directrix/check_exact.py
python3 notes/directrix/check_sextic.py
python3 notes/directrix/check_porism.py
python3 notes/directrix/check_sextic_porism.py
python3 notes/directrix/check_rotated_porism.py
python3 notes/directrix/check_numeric.py
```

- [Directrices](check_exact.py) checks 12 exact identities, including the angular derivative, chord law, focus, tangency and the [original nonconcentric example](../../CHANGES.md#L64-L71).
- [Cusp sextic](check_sextic.py) checks 26 exact identities, including the specialized axis equation, cusp derivatives, critical factors, regular contacts, ellipse discrepancy, rational inverse, generic line pullback and an independent elimination by resultant.
- [Starting cusps](check_porism.py) checks 12 exact identities and inequalities for the two placements, including the double contacts, equilateral constraint and separation.
- [Corrected porism](check_sextic_porism.py) checks 33 exact identities and conditions for the construction, containment, classification of tangent deltoids, uniqueness and the crossing counterexample. This includes the 56 positive coefficients certifying outer containment on page 7.
- [Rotated ellipse](check_rotated_porism.py) runs 32 exact checks for page 8, including outer containment, the three double contacts, regularity and the radius bounds for both branches of the tangency classification.
- [Numerical check](check_numeric.py) reconstructs the isogonal conic in barycentric coordinates and extracts its directrix independently. With seed 9070, 495 of 500 draws passed. Five were skipped because a vertex lay within $10^{-4}R$ of the pivot tangent. The maximum relative discrepancy was about $1.27 \times 10^{-13}$ against a tolerance of $10^{-7}$.

The five symbolic scripts run 115 exact checks. All six scripts exit with a nonzero status on failure. The [reference output](verification.txt) records one run. Floating-point results may vary slightly. The geometric arguments for coverage, degree and uniqueness are in the note.

## Rebuild the PDF

Run from the repository root with pdfLaTeX, Latin Modern and TikZ installed. The diagrams are drawn within the LaTeX source. The separate output directory preserves the checked-in PDF.

```sh
mkdir -p build/directrix
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
```

OpenAI ChatGPT assisted with the proof, verification scripts, figures and writing. Independent peer review is pending.
