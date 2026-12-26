"""Exact algebra for 'A Steiner deltoid porism on a sextic oval'.

Run with Python 3 and SymPy. Analytic and geometric arguments are in the note.
The script uses no numerical tolerances and does not depend on assert statements.
"""

import sympy as sp

q, v, lam, n = sp.symbols("q v lambda n", nonzero=True)
rho, k, w, L, r, b, A, B = sp.symbols("rho k w L r b A B", real=True)
u, t, h = sp.symbols("u t h", real=True)


def check(label, condition):
    if not condition:
        raise AssertionError(label)
    print("PASS ", label)


def zero(label, value):
    check(label, sp.cancel(value) == 0)


def star(expr):
    # Real coefficients and unit circle variables only.
    return expr.xreplace({x: 1/x for x in (q, v, lam, n)})


def real(expr):
    return (expr + star(expr))/2


def norm2(expr):
    return expr * star(expr)


def cusp(z):
    return 3*z - rho*z**3


def construction():
    D = 2*q + lam*(rho - q**-2)
    E = q + rho/q
    N = q - rho/q
    zero("ordinary cusp velocity factor", q*D.diff(q) - 2*(q**3 + lam)/q**2)
    zero("cusp locus", D.subs(lam, -q**3) - cusp(q))
    zero("common disk", norm2(D - 2*q) - norm2(N))
    zero("outer disk bound identity", norm2(cusp(v) - 2*q) - norm2(N)
         - 2*norm2(v-q)*(3-rho*real(2*v**2 + v*q)))
    f = q*(q**2-rho)/(1-rho*q**2)
    zero("inner contact factor", D-E-(1-rho*q**2)*(f-lam)/q**2)
    zero("contact cannot be a cusp",
         (f+q**3)*(1-rho*q**2)/(2*q**3) - (1-rho*real(q**2)))
    zero("contact angular derivative",
         q*f.diff(q)/f-1-2*(1-rho**2)/norm2(q**2-rho))


def converse():
    # Use c, cbar as independent placeholders for the two complex coordinates.
    c, cb, x = sp.symbols("c cbar x")
    D = c + r*(2*q-lam/q**2)
    Db = cb + r*(2/q-q**2/lam)
    P = r*lam+c*x+cb*x**2+r*x**3/lam
    zero("tangent normal", (q*D.diff(q)/n+n*q*Db.diff(q)).subs(q, lam/n**2))
    zero("signed offset polynomial",
         (n**3*(D/n+Db*n)).subs(q, lam/n**2)-P.subs(x, n**2))
    zero("ellipse offset", (4*n**6*norm2(A*n+B/n)
         - 4*n**4*(A*n**2+B)*(A+B*n**2)))
    prod = (r*lam+c*x)*(cb+r*x/lam)
    zero("coefficient comparison", prod-(A*x+B)*(A+B*x)
         - ((r*lam*cb-A*B)+(r**2+c*cb-A**2-B**2)*x+(r*c/lam-A*B)*x**2))
    zero("two possible scales", ((r**2+b**2)-(A**2+B**2))*r**2
         - (r**2-A**2)*(r**2-B**2) - ((r*b)**2-(A*B)**2))
    Z = 2*q + lam*(k-q**-2)
    residual = real(Z)**2/(1+k)**2 - ((Z-star(Z))/2)**2/(1-k)**2 - 1
    zero("enclosure selects scale", residual
         - 2*(1+k*real(lam/q))*norm2(q**3-k*q-lam*(1-k*q**2))/(1-k**2)**2)

    ratio = (q**2-k)/(1-k*q**2)
    zero("extra crossings cannot coincide with tangencies",
         (1+k*real(ratio))*norm2(1-k*q**2) - (1-k**2)*(1-k*real(q**2)))

    # The velocity is i*T. Real projection onto T removes the variation in t
    # when rho changes with the polar angle held fixed.
    T = q*cusp(q).diff(q)
    W = real(q**2)
    zero("polar angle derivative", real(T/cusp(q))
         - 3*(3+rho**2-4*rho*W)/(9+rho**2-6*rho*W))
    g = (rho-w)/(3+rho**2-4*rho*w)
    zero("radial derivative at fixed angle",
         real(-q**3*star(T))/real(cusp(q)*star(T))-g.subs(w, W))
    zero("strict monotonicity", g.diff(w)+3*(1-rho**2)/(3+rho**2-4*rho*w)**2)


def implicit(W, Y2, scale, shape):
    return ((W-scale**2*(3-shape)**2)*(W-scale**2*shape*(3+shape))**2
            - 108*scale**4*shape*Y2)


def example():
    X2 = (1-h)*(3-rho+4*rho*h)**2
    Y2 = h*(3-3*rho+4*rho*h)**2
    zero("oval radial coordinate", X2+Y2-(3-rho)**2-12*rho*h)
    zero("implicit sextic", implicit(L**2*(X2+Y2), L**2*Y2, L, rho))
    zero("isolated points inside ellipse", (1+rho)**2-rho*(3+rho)-(1-rho))
    scale, shape = 185, sp.Rational(147, 185)
    C = (scale*cusp(q)).subs(rho, shape)
    check("strict nesting", C.subs(q, 1) == 408 > 382)
    zero("top cusp", C.subs(q, sp.I)-702*sp.I)
    for sign in (-1, 1):
        p = (sign*4*sp.sqrt(3)-sp.I)/7
        zero(f"unit parameter {sign}", sp.expand(p*sp.conjugate(p))-1)
        zero(f"side cusp {sign}", C.subs(q, p)-(sign*240*sp.sqrt(3)-18*sp.I))

    # Put v=u+i*sin(t), D=i[222+160(2v+v^-2)].
    x2 = 320**2*(1-u)**2*(1-u**2)
    y = 62+320*u+320*u**2
    zero("three tangencies and two crossings", x2/382**2+y**2/62**2-1
         - 320*(u+1)*(111*u+80)*(160*u+31)**2/35058241)
    speed2 = (320*(u-1)*(2*u+1))**2 + (1-u**2)*y.diff(u)**2
    zero("regularity away from cusps", speed2-204800*(1-u)*(2*u+1)**2)
    check("contact and crossing parameters", -1 < sp.Rational(-80, 111)
          < sp.Rational(-1, 2) < sp.Rational(-31, 160) < 1)
    # The imaginary component of a cusp is sin(t)*(3(r-b)+4b*sin(t)^2).
    Xsq = (1-h)*(3*r-b+4*b*h)**2
    zero("off-axis parameter gives a real cusp",
         Xsq.subs(h, 3*(b-r)/(4*b))-b*(b+3*r))
    options = {(3*R-B0)**2 for R, B0 in [(222, 160), (160, 222)]}
    options.add(222*(222+3*160))
    check("408 is impossible", options == {506**2, 258**2, 155844} and 408**2 not in options)

    G = implicit(x2+y**2, y**2, scale, shape)
    P = sp.Poly(G, u).exquo(sp.Poly(512000*(u-1)*(2*u+1)**2, u))
    check("exact outer factorization", P.degree() == 6)
    coeffs = []
    for j in range(-4, 4):
        z = (j+(j+1)*t)/(4+4*t)
        poly = sp.Poly(sp.cancel((4+4*t)**6 * P.as_expr().subs(u, z)), t)
        coeffs.extend(poly.all_coeffs())
    check("all 56 coefficients positive", len(coeffs) == 56 and min(coeffs) == 193794459648)


if __name__ == "__main__":
    construction()
    converse()
    example()
