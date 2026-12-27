# Two conjectures and seven challenges on Poncelet parabolas: changes

# Version 2 (27 December 2026)

## Challenge 1, the Simson-line half: a deltoid, not a parametrization
Challenge 1 asks for the envelope of the directrix and/or the Simson line over the homothetic family with a fixed Brianchon point. Version 1 answered the directrix half (the directrices are concurrent, a degenerate envelope coming from a quadratic form) and left the Simson-line half as a bare support-function parametrization. That envelope is governed by a cubic: its support function is a homogeneous cubic in the normal. Version 2 adds **Theorem 7**:

- the Simson lines envelop a **Steiner deltoid** (tricuspid quartic of class three) with center z₀ = Ap − (a²+b²)d₀/4 − (a²−b²)d̄₀/8 and inradius ρ = (a²−b²)|d₀|/8, where d₀ = A⁻ᵀp;
- its cusps are z₀ + 3ρu with u³ = d₀/|d₀|, and its implicit equation in centered rotated coordinates is (x²+y²)² + 18ρ²(x²+y²) − 8ρ(x³−3xy²) − 27ρ⁴ = 0;
- as p moves, z₀ traces the concentric conic ((5a²−b²)cos φ/(8a), (5b²−a²)sin φ/(8b)); for a = b the deltoid collapses to the point ap/2 (the special case stated in version 1).

The proof splits the support function into its first and third harmonics; the class-three claim follows because the homogenized line coordinates have no common zero when a ≠ b. No result of version 1 changes. Former Theorem 7 (Challenge 7) is now Theorem 8.

- New figure: `figures/fig3_simson_deltoid.pdf/png` (script `figures/fig3_simson_deltoid.py`).
- New check: `scripts/c8_ch1_deltoid.py` (output in `scripts/out/`). It rebuilds each inparabola from its Brianchon point in barycentric coordinates and recovers the vertex tangent independently (max error 7e-15), checks the harmonic split exactly with SymPy, the cusps, the inradius, the center conic and the implicit quartic (relative residual 1e-13), and the implicit degree 4.
- Abstract and header updated (Version 2, 27 December 2026).

## Amendments from the 19 December reference checks, now applied
The three LaTeX amendments recorded below were applied verbatim: the final paragraph of Section 3 (the Odehnal–Reznik directrix remark, which also removes the stray sentence about the tangent at p), and bibliography items [2] and [3].

# Version 1: changes from the uploaded draft

## Review result
Every formula, sign and degree in the uploaded draft was reproduced. Numerical checks agree to about 10⁻⁹ or better; the degrees (6 and 6 in Challenges 3 and 4, 4 in Challenge 5, 4 in Challenge 6) were confirmed exactly with computer algebra. No mathematical errors were found. Scripts and outputs are in `scripts/`.

## Fixes and additions
- Credit: the vertex formula (1) now also cites Garcia, Helman and Reznik, arXiv:2409.19464, Theorem 1 [4], and the winding argument names the Blaschke product of Daepp, Gorkin and Mortini [5].
- Challenge 1: the symbol λ there is the local value r₁r₂r₃/p³ in the rotated frame, not the global abc of (1). The text now says so; the identity fails with the global value.
- Page references ("page 2", "page 6", "the next page") replaced by section and equation references.
- Each answered conjecture or challenge now opens with a boxed theorem stating the result, labeled with its number in Reznik and Garcia [1].
- Two figures added: Simson lines through W with the W-ellipse, and the directrix envelope (page 1); perspector loci and the path of their centers in the three families (Section 6).

## Reference checks completed: 19 December 2026

The outstanding source checks are closed. The amendments below are proposals for a future revision; the deposited manuscript, repository PDF, and LaTeX source have not been changed.

- **[2] confirmed.** The [publisher's full text](https://link.springer.com/article/10.1007/s00010-026-01274-w) names Ronaldo Alves Garcia followed by Liliana Gabriela Gheorghe, with no third author: *Aequationes mathematicae* **100**, article **31** (2026), published 16 March 2026. Equation (3.1), in Section 3, is exactly the symmetric-sum parametrization cited in Section 1 of this note. Author order, initials, volume, year, and DOI are correct; spell out “article 31” for clarity.
- **[3], Theorem 4 confirmed.** The [author-hosted paper](https://sodwana.uni-ak.ac.at/geom/mitarbeiter/odehnal/publ/cpcp.pdf), pp. 7–8, establishes concurrence of the circumparabola axes for a fixed circle pivot. Its equation (15) agrees with the bicentric specialization of this note's concurrence point, as checked below.
- **[3], directrix remark checked.** Section 2, p. 3, fixes the family definition. The proof of Theorem 7, p. 11, varies the triangle parameter while retaining the tangent-point parameter. The immediately following assertion that the directrix envelopes have degree three is incorrect for this family: the envelope is a nondegenerate parabola. Theorem 7 itself concerns vertex loci; the correction is confined to the subsequent directrix remark.
- **[3], bibliographic year clarified.** The [Springer chapter record](https://link.springer.com/chapter/10.1007/978-3-031-13588-0_4) and its BibTeX export use **2023**, volume 146, pp. 47–58, DOI `10.1007/978-3-031-13588-0_4`. First online was 13 August **2022**. The reference should use 2023 for the cited proceedings volume.

### Parameter comparison and mathematical check

Write the source's parameters as `T_OR, U_OR` to distinguish them from the scalar quantities `T,U` in this note's proof.

| Quantity | Odehnal–Reznik [3] | This note, bicentric case |
|---|---|---|
| Fixed circles | Circumcircle centered at `d`, radius `R`; incircle centered at 0 | Unit circumcircle; coincident caustic foci `f=g=-d/R` |
| Fixed tangent point | `Q(U_OR)` | `p` |
| Varying triangle | `T_OR` | `lambda=abc` |
| Circumparabola | Isogonal image of the tangent at `Q` | Isogonal image of the tangent at `p` |

Explicitly, if `w=x+iy` denotes source coordinates, the similarity and parameter dictionary are

\[
z=(w-d)/R,\qquad f=g=-d/R,\qquad
p=\frac{1-U_{\rm OR}^2+2iU_{\rm OR}}{1+U_{\rm OR}^2}.
\]

The subsequent rotation by `1/p` is exactly the rotation used in Section 3. Thus the fixed-pivot family in [3] is contained in Theorem 2, with the same parameter held fixed.

For the axes, transforming the concurrence point back gives

\[
d+RA(p)=\frac d2+\frac R4p+\frac{d^2}{4Rp},
\]

which is precisely [3, Eq. (15)] after substituting the displayed expression for `p` and their `sigma=R+d, delta=R-d`.

For the directrices, the quadratic line equation already proved in Section 3 is

\[
q(h)=X+hY+k[1+(uh-v)^2]=0.
\]

The simultaneous equations `q=0, dq/dh=0` give

\[
(Y-2kuv)^2=4ku^2\bigl(X+k(1+v^2)\bigr).
\]

Here `k>0` and `u>1`, so this is a nondegenerate degree-two conic. Every finite real `h` occurs; the excluded degenerate circumparabola corresponds to `h=infinity`.

For an explicit example in [3]'s own coordinates, take `R=1, d=1/2, r=3/8, U_OR=0`. Euler's relation `d^2=R^2-2Rr` holds and the fixed tangent is `x=3/2`. The directrices and their envelope become

\[
x+hy=-\frac{25}{32}(1+h^2),\qquad
256y^2-800x-625=0.
\]

The source's axis direction [3, Eq. (6)] gives `h=(9-7T_OR^2)/(T_OR^3-15T_OR)` where this ratio is finite. This is a nonconcentric Chapple family, not a limit in which the circle pair collapses.

Exact symbolic checks confirmed the general resultant
`Res_h(q,dq/dh)=-k*u^2*((Y-2*k*u*v)^2-4*k*u^2*(X+k*(1+v^2)))`,
the contact-point substitution, the concurrence identity, and the source-coordinate example. No change to Theorem 2 or its proof is needed.

### Exact LaTeX amendments (applied in version 2)

**1. Replace the final paragraph of Section 3**, beginning “The tangent at $p$ stays fixed.”, with:

```latex
In [3, Section~2], write $T_{\mathrm{OR}},U_{\mathrm{OR}}$
for the parameters called $T,U$ there.  The first selects
the Chapple triangle and the second selects the tangency
point $Q$ on the fixed circumcircle.  The proof of
[3, Theorem~7] varies $T_{\mathrm{OR}}$ with
$U_{\mathrm{OR}}$ fixed.  This is precisely the bicentric
specialization $f=g$ of our fixed-tangent construction.
The subsequent remark assigning degree three to the
directrix envelope therefore requires correction:
\eqref{eq:env} gives a nondegenerate parabola.
This correction concerns the directrix-envelope remark;
the vertex-locus assertion of [3, Theorem~7] is separate.
```

**2. Replace bibliography item [2]** with the following clarification; its mathematical attribution is unchanged:

```latex
\item[{[2]}] R.~A.~Garcia and L.~G.~Gheorghe.
Poncelet pairs via isogonal conjugacy.
\emph{Aequationes Mathematicae} 100, article~31 (2026).
\url{https://doi.org/10.1007/s00010-026-01274-w}.
```

**3. Replace bibliography item [3]** with the publisher's citation year and complete chapter locator:

```latex
\item[{[3]}] B.~Odehnal and D.~Reznik.
Circumparabolas in Chapple's porism.
In L.-Y.~Cheng (ed.),
\emph{ICGG 2022---Proceedings of the 20th International
Conference on Geometry and Graphics},
Lecture Notes on Data Engineering and Communications
Technologies, vol.~146, Springer, Cham, 47--58 (2023).
\url{https://doi.org/10.1007/978-3-031-13588-0_4}.
```

The existing Theorem 4 citation needs no amendment. The first replacement also resolves the previously flagged standalone tangent sentence. These three replacements were applied in version 2.

## Layout and author block
- Author line under the title: Nicholas Perry, ORCID 0009-0006-4412-4445 (linked), Independent researcher, Council Bluffs, Iowa. PDF metadata names the author and title.
- Retyped in LaTeX (no source was supplied) in the house style of the earlier published notes: navy sans-serif title and numbered sections, theorem statements in shaded boxes, "Research draft" running header, author name in the footer, numbered reference list.
- Closing line: "Prepared with AI assistance in the research, writing and code. Independent review is pending."
