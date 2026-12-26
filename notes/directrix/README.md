# Directrices and cusp loci in Chapple’s porism

Nicholas Perry · 25 December 2026 · [Four-page PDF](directrix-theorem.pdf) · [LaTeX source](directrix-theorem.tex)

This standalone correction concerns [Odehnal and Reznik, *Circumparabolas in Chapple’s Porism*](https://doi.org/10.1007/978-3-031-13588-0_4). The page numbers below refer to the author-hosted PDF. The [deposited manuscript](../../poncelet-parabolas.pdf) is unchanged.

| Note | Claim in the source | Result |
|---|---|---|
| p. 1 | [Remark after Theorem 7, p. 11](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=11) | For each fixed pivot the directrices are exactly the tangents to a parabola focused at the incenter. Theorem 7 itself concerns vertices. |
| pp. 2–3 | [Theorem 6, equation (17), pp. 8–9](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=8) | The inner ellipse retains its three contacts per complete deltoid. For nonconcentric circles the cusps trace a rational sextic meeting the proposed outer ellipse only at the four axis intercepts. |
| p. 4 | [Proposed porism, p. 9](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=9) | For ellipses with horizontal and vertical semiaxes (25, 7) and (39, 78), a leftmost starting cusp permits three contacts. A topmost starting cusp forces a vertical gap of at least 29/7. |

The directrix theorem excludes the triangle through the pivot. The deltoids include limiting points at excluded vertex pivots. The exact cusp counterexample uses a nonvertex pivot and requires no limiting argument.

## Reproduce the checks

Run from the repository root with Python 3.10 or later. The reference run used Python 3.12.16, SymPy 1.14.0 and NumPy 2.3.5.

```sh
python3 -m pip install sympy numpy
python3 notes/directrix/check_exact.py
python3 notes/directrix/check_sextic.py
python3 notes/directrix/check_porism.py
python3 notes/directrix/check_numeric.py
```

- [Directrices](check_exact.py) checks 12 exact identities, including the angular derivative, chord law, focus, tangency and the [original nonconcentric example](../../CHANGES.md#L64-L71).
- [Cusp sextic](check_sextic.py) checks 26 exact identities, including the specialized axis equation, cusp derivatives, critical factors, regular contacts, ellipse discrepancy, rational inverse, generic line pullback and an independent elimination by resultant.
- [Starting cusps](check_porism.py) checks 12 exact identities and inequalities for the two placements, including the double contacts, equilateral constraint and separation.
- [Numerical check](check_numeric.py) reconstructs the isogonal conic in barycentric coordinates and extracts its directrix independently. With seed 9070, 495 of 500 draws passed. Five were skipped because a vertex lay within $10^{-4}R$ of the pivot tangent. The maximum relative discrepancy was about $1.27 \times 10^{-13}$ against a tolerance of $10^{-7}$.

All four scripts exit with a nonzero status on failure. The [reference output](verification.txt) records one run. Floating-point results may vary slightly. The geometric arguments for coverage, degree and uniqueness are in the note.

## Rebuild the PDF

Run from the repository root with pdfLaTeX, Latin Modern and TikZ installed. The diagrams are drawn within the LaTeX source. The separate output directory preserves the checked-in PDF.

```sh
mkdir -p build/directrix
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
```

OpenAI ChatGPT assisted with the proof, verification scripts, figures and writing. Independent peer review is pending.
