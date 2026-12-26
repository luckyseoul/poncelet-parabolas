"""Exact checks for the Steiner deltoids and cusp sextic in Chapple's porism.

Run with Python 3 and SymPy. The geometric range is 0 <= rho = (d/R)^2 < 1.
Use unit complex q for the pivot and lam for the triangle. The complex
coordinates Z and W become independent variables for elimination.
"""

import sympy as s

q, lam, rho, Z, W = s.symbols("q lambda rho Z W")


def check(label, expr):
    """Require an exact rational identity even when Python uses -O."""
    residue = s.cancel(expr)
    if residue != 0:
        raise AssertionError(f"{label}: {s.factor(residue)}")
    print(f"PASS  {label}")


def star(expr):
    """Conjugate a real-coefficient expression on the two unit circles."""
    return expr.subs({q: 1 / q, lam: 1 / lam}, simultaneous=True)


def check_example(line):
    # In (12) take R=1, d=1/2, T=0. Divide by the common scale sigma^2/4.
    U, x, y = s.symbols("U x y", real=True)
    delta, sigma = s.Rational(1, 2), s.Rational(3, 2)
    axis12 = (
        2 * (delta + sigma) * (1 + U**2) * sigma**2 * (-x + U * y)
        - (delta**2 * sigma**2 + 2 * delta * sigma**3) * U**2
        + sigma**4
    )
    axis = 16 * (1 + U**2) * (-x + U * y) + 9 - 7 * U**2
    check("specialization of (12)", 4 * axis12 / sigma**2 - axis)

    # T=0 means v=1, hence lambda=1. In this example Z=4(z-1/4).
    general = line.subs(
        {
            q: (1 + s.I * U) / (1 - s.I * U),
            lam: 1,
            rho: s.Rational(1, 4),
            Z: 4 * x - 1 + 4 * s.I * y,
            W: 4 * x - 1 - 4 * s.I * y,
        }
    )
    check(
        "complex axis agrees with (12)",
        -2 * (1 - s.I * U) * (1 + U**2) * general - axis,
    )
    cusp = {x: s.Rational(11, 16), y: 3 * s.sqrt(3) / 8}
    check(
        "triple root at the stated cusp",
        axis.subs(cusp) - 6 * s.sqrt(3) * (U - 1 / s.sqrt(3)) ** 3,
    )
    determinant = s.Matrix([axis, axis.diff(U)]).jacobian([x, y]).det()
    check(
        "axis and derivative determine one point", determinant + 256 * (1 + U**2) ** 2
    )
    ellipse = ((16 * x - 4) / 11) ** 2 + (16 * y / 13) ** 2
    check(
        "ellipse (17) test = 1 + 900/20449",
        ellipse.subs(cusp) - 1 - s.Rational(900, 20449),
    )


def check_family(line):
    # Normalize by the circumradius, take the incenter at zero and let
    # xi=d/R, so the pivot, vertex and concurrence point are q+xi, v+xi
    # and (q+xi)^2/(4q). Reflection takes the chord to the axis.
    v, xi = s.symbols("v xi")
    reflected = ((v + xi) / (1 / v + xi)) ** 2 * (1 / v - 1 / q) / (v - q)
    triangle = v * ((v + xi) / (1 + xi * v)) ** 2
    check("reflected axis direction", reflected + triangle / q)
    check("normalized concurrence point", (q + xi) ** 2 / q - 2 * xi - q - xi**2 / q)

    # Axis through A with direction squared -lambda/q is
    # (Z-A) + (lambda/q)(W-conjugate(A)) = 0.
    A = q + rho / q
    check("axis through concurrence point", line - q * (Z - A) - lam * (W - star(A)))
    point = 2 * q + lam * (rho - q**-2)
    on_curve = {Z: point, W: star(point)}
    check("axis at its envelope", line.subs(on_curve))
    check("axis derivative at fixed triangle", line.diff(q).subs(on_curve))

    # Remove i from both angular velocities. This changes neither parallelism
    # nor the rank. The antisymmetric product is a constant times the Jacobian.
    a, b = q * point.diff(q), lam * point.diff(lam)
    determinant = a * star(b) - b * star(a)
    critical = (
        -2 * (lam + q**3) * (q**3 - rho * q - lam * (1 - rho * q**2)) / (lam * q**3)
    )
    check("full angular determinant factorization", determinant - critical)
    contact = q * (q**2 - rho) / (1 - rho * q**2)
    check("regular branch lies on unit circle", contact * star(contact) - 1)
    check("regular contact on inner ellipse", point.subs(lam, contact) - A)
    # The last factor is 2(1-rho*cos(2t)), positive for 0 <= rho < 1.
    check(
        "separation of contact and cusp parameters",
        (contact + q**3) * (1 - rho * q**2) / q**3 - (2 - rho * (q**2 + q**-2)),
    )

    # Differentiate with triangle fixed, then set lambda = -q^3.
    check("cusp condition", point.diff(q) - 2 * (q**3 + lam) / q**3)
    velocity = s.I * q * point.diff(q)
    acceleration = s.I * q * velocity.diff(q)
    third = s.I * q * acceleration.diff(q)
    check("cusp second derivative", acceleration.subs(lam, -(q**3)) + 6 * q)
    check("cusp third derivative", third.subs(lam, -(q**3)) - 6 * s.I * q)
    locus = point.subs(lam, -(q**3))
    check("cusp locus", locus - (3 * q - rho * q**3))
    check("concentric limit", locus.subs(rho, 0) - 3 * q)
    return locus


def check_degree(locus):
    # For 0<rho<1 the inverse exists on a dense open set, since its
    # denominator is already nonzero at q=1. No multiple tracing occurs.
    image = {Z: locus, W: star(locus)}
    check(
        "product of complex coordinates",
        (Z * W).subs(image) - (9 + rho**2 - 3 * rho * (q**2 + q**-2)),
    )
    num = W**2 * Z - rho**2 * W - 3 * rho * Z
    den = rho**3 - rho * W * Z - 9 * rho + 3 * W**2
    check("rational inverse recovers q", (num - q * den).subs(image))
    check(
        "inverse denominator at q=1",
        den.subs(image).subs(q, 1) - 9 * (rho - 3) * (rho - 1),
    )

    # A generic line aZ+bW+c=0 pulls back to a degree-six equation with
    # constant term -b*rho and leading coefficient -a*rho.
    a, b, c = s.symbols("a b c")
    pullback = q**3 * (a * locus + b * star(locus) + c)
    check(
        "generic line pullback",
        pullback - (-a * rho * q**6 + 3 * a * q**4 + c * q**3 + 3 * b * q**2 - b * rho),
    )
    # Independent elimination: the top homogeneous part is exactly -Z^3 W^3.
    implicit = s.resultant(rho * q**3 - 3 * q + Z, W * q**3 - 3 * q**2 + rho, q)
    expected = (
        (rho**2 - Z * W) ** 3
        - 18 * rho**4
        + 9 * rho**2 * Z * W
        + 81 * rho**2
        - 27 * rho * (W**2 + Z**2)
        + 9 * (Z * W) ** 2
    )
    check("implicit sextic by resultant", implicit - expected)
    check("implicit sextic on cusp parametrization", implicit.subs(image))


def check_ellipse_gap(locus):
    # u=cos(t), sin(t)^2=1-u^2. Compare the ellipse expression directly
    # with the parametrized cusp locus before factoring the gap.
    u = s.symbols("u")
    x = (locus + star(locus)) / 2
    y_squared = -((locus - star(locus)) ** 2) / 4
    gap = (
        16
        * rho**2
        * u**2
        * (1 - u**2)
        * (1 / (9 - rho**2) + (1 - u**2) / (3 - rho) ** 2 + u**2 / (3 + rho) ** 2)
    )
    check(
        "ellipse (17) gap positive off the axes for 0 < rho < 1",
        x**2 / (3 - rho) ** 2
        + y_squared / (3 + rho) ** 2
        - 1
        - gap.subs(u, (q + 1 / q) / 2),
    )


def main():
    line = q * Z + lam * W - q**2 - rho - lam / q - lam * rho * q
    check_example(line)
    locus = check_family(line)
    check_degree(locus)
    check_ellipse_gap(locus)


if __name__ == "__main__":
    main()
