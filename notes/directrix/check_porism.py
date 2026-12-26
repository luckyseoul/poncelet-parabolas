"""Exact certificates for the two starting cusps in the page 9 porism test."""

from sympy import Rational, cancel, symbols


def check(name, condition):
    """Keep checks active under python -O."""
    if not condition:
        raise AssertionError(name)
    print(f"PASS  {name}")


def left_cusp():
    # z = 9 + 16(2 exp(it) - exp(-2it)), u = cos(t), y = f(u) sin(t).
    u = symbols("u", real=True)
    x = 25 + 32 * u - 32 * u**2
    f = 32 * (1 + u)
    y_sq = (1 - u**2) * f**2
    speed_sq = (1 - u**2) * x.diff(u) ** 2 + (u * f - (1 - u**2) * f.diff(u)) ** 2
    cusp_factor = (u + 1) * (2 * u - 1) ** 2
    check(
        "three cusp parameters at cos(t) = -1, 1/2",
        cancel(speed_sq - 2048 * cusp_factor) == 0,
    )
    # At the cusps the outer residual vanishes. Else it is strictly negative.
    outer = x**2 / 39**2 + y_sq / 78**2 - 1
    check(
        "all cusps on the outer ellipse and all arcs inside",
        cancel(outer - 64 * cusp_factor * (3 * u - 10) / 1521) == 0,
    )
    check("left starting cusp", x.subs(u, -1) == -39 and y_sq.subs(u, -1) == 0)

    # The center 9 has winding number one since 2 exp(it) dominates exp(-2it).
    # The radius bound puts the origin in the same interior component.
    radius_sq = (x - 9) ** 2 + y_sq
    check(
        "distance from the deltoid center is at least 16 > 9",
        cancel(radius_sq - 16**2 * (1 + 4 * (1 - u) * (2 * u + 1) ** 2)) == 0,
    )
    inner = x**2 / 25**2 + y_sq / 7**2 - 1
    # The residual is nonnegative on [-1,1] since 9u+16 >= 7.
    # Thus the connected open inner ellipse cannot cross the deltoid.
    check(
        "inner ellipse enclosed with exactly three contact parameters",
        cancel(inner - 64 * (1 - u) * (9 * u + 16) * (32 * u + 25) ** 2 / 30625) == 0,
    )
    # Differentiate with respect to t, including the endpoint cos(t) = 1.
    first_sq = (1 - u**2) * inner.diff(u) ** 2
    second = (1 - u**2) * inner.diff(u, 2) - u * inner.diff(u)
    for c in (1, Rational(-25, 32)):
        check(
            f"regular double contact at cos(t) = {c}",
            inner.subs(u, c) == first_sq.subs(u, c) == 0
            and second.subs(u, c) > 0
            and speed_sq.subs(u, c) > 0,
        )
    check("distinct upper and lower contacts", y_sq.subs(u, Rational(-25, 32)) > 0)


def top_cusp():
    # The two remaining vertices of the equilateral cusp triangle must be
    # equidistant from (0,78). On the ellipse this forces equal heights.
    u = symbols("u", real=True)
    x_sq = 39**2 * (1 - u**2)
    dist_sq = x_sq + 78**2 * (1 - u) ** 2
    check(
        "apex chord strictly decreases with height",
        cancel(dist_sq.diff(u) + 39**2 * (2 + 6 * (1 - u))) == 0,
    )
    # The other two cusps have opposite x. The root u=1 repeats the apex.
    check(
        "equilateral constraint forces the other two cusps to height 78/7",
        cancel(dist_sq - 4 * x_sq - 39**2 * (u - 1) * (7 * u - 1)) == 0,
    )
    height = Rational(78, 7)
    center = (78 + 2 * height) / 3
    scale = (78 - center) / 3
    # Every deltoid with an upward cusp has form i(center + scale*(2q+q^-2)).
    # The cusp triangle fixes this center and scale, up to its own symmetries.
    check(
        "forced deltoid has the required cusp triangle",
        center - 3 * scale / 2 == height
        and 27 * scale**2 / 4 == x_sq.subs(u, Rational(1, 7)),
    )
    y = center + scale * (2 * u + 2 * u**2 - 1)
    check(
        "strict separation from the inner ellipse by at least 29/7",
        cancel(y - 7 - Rational(29, 7) - Rational(208, 7) * (u + Rational(1, 2)) ** 2)
        == 0,
    )


if __name__ == "__main__":
    left_cusp()
    top_cusp()
