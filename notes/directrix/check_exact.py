"""Verify the geometric and algebraic identities in directrix-theorem.tex."""

from sympy import Matrix, Rational, cancel, diff, eye, factor, resultant, symbols


def check(name, expression):
    """Require a rational identity, even under python -O."""
    residue = cancel(expression)
    if residue != 0:
        raise AssertionError(f"{name}: {factor(residue)}")
    print(f"PASS  {name}")


def unit(t):
    """Unit vector at angle 2 arctan(t)."""
    return Matrix([1 - t**2, 2 * t]) / (1 + t**2)


def main():
    R, D, r, h, x, y, a, t, m = symbols("R D r h x y a t m", real=True)

    # I is the origin. Use OQ as horizontal and m=tan(beta/2), t=tan(theta/2).
    # The omitted points of the rational charts follow by continuity.
    horizontal = Matrix([1, 0])
    Q = D * unit(m)
    O = Q - R * horizontal
    P = O + R * unit(t)
    e = (2 * unit(m) * unit(m).T - eye(2)) * horizontal
    scale = D**2 / (4 * R)
    inradius = (R**2 - O.dot(O)) / (2 * R)
    chord_normal = Matrix([1, t])
    check("Q projection", e.dot(Q) - 2 * scale - inradius)
    check(
        "radial projection",
        e.dot(P - O) - R * (2 * unit(m).dot(chord_normal) ** 2 / (1 + t**2) - 1),
    )
    check("line through P and Q", (P - Q).dot(chord_normal))
    distance_sq = Q.dot(chord_normal) ** 2 / (1 + t**2)
    check(
        "chord law",
        distance_sq - 2 * scale * e.dot(P) - inradius * (2 * scale + inradius),
    )

    # Verify 2 d(arg P)/dtheta = 1 + (R^2 - d^2)/|P|^2 after clearing |P|^2.
    cross = P[0] * P[1].diff(t) - P[1] * P[0].diff(t)
    check(
        "reflected angular derivative",
        cross * (1 + t**2) - P.dot(P) - (R**2 - O.dot(O)),
    )

    # Use e as horizontal. The axis has unit direction (1,h)/sqrt(1+h^2).
    k = (a + r) ** 2 / (2 * a)
    q = x + h * y + k * (1 + h**2)
    conic = (x - a) ** 2 + y**2 - (x + h * y) ** 2 / (1 + h**2) - (a + r) ** 2
    check(
        "focus and directrix",
        (x - a + k) ** 2 + (y + k * h) ** 2 - q**2 / (1 + h**2) - conic,
    )
    check("focus off directrix", q.subs({x: a - k, y: -k * h}) - a)
    check(
        "exact tangency", q.subs({x: k * (t**2 - 1), y: -2 * k * t}) - k * (t - h) ** 2
    )
    check("resultant", resultant(q, diff(q, h), h) + k * (y**2 - 4 * k * (x + k)))
    check("physical scale", k.subs(a, scale) - (D**2 + 4 * R * r) ** 2 / (8 * R * D**2))
    check("concentric", k.subs({a: R / 4, r: R / 2}) - 9 * R / 8)
    check(
        "nonconcentric example",
        k.subs({a: Rational(9, 16), r: Rational(3, 8)}) - Rational(25, 32),
    )


if __name__ == "__main__":
    main()
