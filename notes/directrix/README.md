# The directrix envelope in Chapple’s porism

Nicholas Perry · 25 December 2026 · [One-page PDF](directrix-theorem.pdf) · [LaTeX source](directrix-theorem.tex)

This standalone note corrects the remark immediately after Theorem 7 in [Odehnal and Reznik, p. 11 of the author’s PDF](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf#page=11) ([published chapter](https://doi.org/10.1007/978-3-031-13588-0_4)). Theorem 7 concerns the moving vertices and is unaffected. The [deposited manuscript](../../poncelet-parabolas.pdf) is unchanged.

Fix a pivot $Q$ on the circumcircle of radius $R$. As the triangle varies with fixed incircle of center $I$ and radius $r$, the directrices of the isogonal images of the tangent at $Q$ are exactly the tangents to one parabola with focus $I$. The triangle with vertex $Q$ is excluded. In the coordinates of the note,

$$
y^2=4k(x+k),\qquad a=\frac{IQ^2}{4R},\qquad k=\frac{(a+r)^2}{2a}>0.
$$

The proof covers all admissible circle pairs, including concentric circles. It recovers the [nonconcentric example](../../CHANGES.md#L64-L71) with $k=25/32$.

## Reproduce the checks

Run from the repository root with Python 3.10 or later. The reference run used Python 3.12.16, SymPy 1.14.0 and NumPy 2.3.5.

```sh
python3 -m pip install sympy numpy
python3 notes/directrix/check_exact.py
python3 notes/directrix/check_numeric.py
```

- [Exact checks](check_exact.py) verify 12 rational identities, including the angular derivative, chord distance, focus–directrix equation, double contact and elimination of the line parameter.
- [Numerical check](check_numeric.py) constructs the isogonal conic in barycentric coordinates and extracts its directrix independently. With seed 9070, 495 of 500 draws passed. Five were skipped because a vertex lay within $10^{-4}R$ of the pivot tangent. The cutoff controls floating-point conditioning. The maximum relative discrepancy was about $1.27 \times 10^{-13}$ against a tolerance of $10^{-7}$.

Both scripts exit with a nonzero status on failure. The [reference output](verification.txt) records one run. Floating-point results may vary slightly. The proof that every tangent occurs is in the note.

## Rebuild the PDF

Run from the repository root with pdfLaTeX and Latin Modern installed. The separate output directory preserves the checked-in PDF.

```sh
mkdir -p build/directrix
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
pdflatex -halt-on-error -output-directory=build/directrix notes/directrix/directrix-theorem.tex
```

OpenAI ChatGPT assisted with the proof, verification scripts and writing. Independent peer review is pending.
