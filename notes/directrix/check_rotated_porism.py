"""Exact checks for §7 of Directrices and cusp loci in Chapple's porism.

Run with Python 3 and SymPy: python3 check_rotated_porism.py
No numerical root finding or floating-point comparisons. The note gives
the topological argument and the double-root argument used in §5.
"""
import sympy as s

I, R = s.I, s.Rational
q, v, lam, n = s.symbols("q v lambda n", nonzero=True)
t, r, b, k = s.symbols("t r b k", real=True)
C = -R(1, 2) - I/4
U = (1+I)/s.sqrt(2)
a, d = R(5, 4), R(3, 4)
A, B = (a+d)/2, (a-d)/2
count = 0


def check(label, ok):
    global count
    if not ok:
        raise AssertionError(label)
    count += 1
    print("PASS", label)


def zero(label, expr):
    check(label, s.cancel(expr) == 0)


def star(z):
    # Conjugation for Laurent expressions with real parameters and unit phases.
    return z.xreplace({q: 1/q, v: 1/v, lam: 1/lam, n: 1/n, I: -I})


def re(z):
    return (z+star(z))/2


def norm(z):
    return z*star(z)


def oval(z):
    return 3*z-z**3/2


def deltoid(z):
    return -R(1, 2)+2*z+z**-2


def placement():
    D = deltoid(q)
    zero("velocity factor", I*q*D.diff(q) - 2*I*(q**3-1)/q**2)
    zero("cusps on the oval", D-oval(q)-(q**3-1)*(q**2-2)/(2*q**2))
    zero("minimum outer radius", norm(oval(v))-R(25, 4)-3*(1-re(v**2)))
    zero("disk radius", norm(D-2*q)-norm(q-1/(2*q)))
    zero("outer disk separation", norm(oval(v)-2*q)-norm(D-2*q)
         - norm(v-q)*(6-re(2*v**2+v*q)))
    check("strict disk bound and interior centers", 6-2-1 > 0 and 2 < R(5, 2))
    zero("rotated frame is isometric", U*s.conjugate(U)-1)
    zero("same deltoid in ellipse coordinates",
         s.expand((deltoid(U*v)-C)*s.conjugate(U) - (2*v+U*(B-v**-2))))
    zero("center offset squared", s.expand((C+R(1, 2))*s.conjugate(C+R(1, 2)))-R(1, 16))
    zero("deltoid radial bound", norm(D+R(1, 2))-1-4*(1+re(q**3)))
    check("center strictly inside unit disk", R(1, 16) < 1)


def contacts():
    # Compute the residual from the two orthogonal projections separately.
    z = (deltoid(q)-C)*s.conjugate(U)
    F = (re(z)/a)**2 + ((z-star(z))/(2*I*d))**2 - 1
    p = (1+I*t)/(1-I*t)
    f = t**3+12*t**2+t-4
    g = 2*t**2+t+2
    zero("rational chart on unit circle", p*s.conjugate(p)-1)
    zero("ellipse residual", F.subs(q, p)-64*g*f**2/(225*(1+t**2)**4))
    zero("missing point q=-1", F.subs(q, -1)-R(128, 225))
    zero("strictly positive factor", 8*g-(4*t+1)**2-15)
    intervals = [(-12, -11), (-1, 0), (0, 1)]
    check("three sign changes", all(f.subs(t, l)*f.subs(t, h) < 0
                                    for l, h in intervals))
    check("one root per interval by Sturm count",
          all(s.Poly(f, t).count_roots(l, h) == 1 for l, h in intervals))
    check("all three roots simple", s.discriminant(f, t) == 26492)
    zero("cusp parameters", (p**3-1)*(1-I*t)**3+2*I*t*(t**2-3))
    check("no contact is a cusp", s.resultant(f, t*(t**2-3), t) == 3904)
    check("exactly double contacts", s.gcd(f, s.diff(f, t)) == 1 and
          s.gcd(f, g*(1+t**2)) == 1)


def classification():
    # Check §5 in the translated and rotated plane, without fixing the phase.
    x, c, cb = s.symbols("x c cbar")
    D = c+r*(2*q-lam/q**2)
    Db = cb+r*(2/q-q**2/lam)
    P = r*lam+c*x+cb*x**2+r*x**3/lam
    zero("normal n^2=lambda/q",
         (q*D.diff(q)/n+n*q*Db.diff(q)).subs(q, lam/n**2))
    zero("signed offset", (n**3*(D/n+n*Db)).subs(q, lam/n**2)-P.subs(x, n**2))
    zero("ellipse support polynomial", n**6*norm(A*n+B/n)
         - n**4*(A*n**2+B)*(A+B*n**2))
    # The degree argument on p. 6 forces P+H=2*(r*lambda+c*x).
    H = 2*(r*lam+c*x)-P
    zero("square comparison", P**2-H**2-4*x**2*(A*x+B)*(A+B*x)
         - 4*x**2*((r*lam*cb-A*B)+(r**2+c*cb-A**2-B**2)*x
                   +(r*c/lam-A*B)*x**2))
    zero("possible scales", (r**2-A**2)*(r**2-B**2)
         - (r**2+b**2-A**2-B**2)*r**2+(r*b)**2-(A*B)**2)
    Z = 2*q+lam*(k-1/q**2)
    residual = (re(Z)/(1+k))**2-((Z-star(Z))/(2*(1-k)))**2-1
    zero("enclosure factor", residual-2*(1+k*re(lam/q))
         *norm(q**3-k*q-lam*(1-k*q**2))/(1-k**2)**2)
    check("swapped branch has a negative arc", 1-A/B < 0)
    zero("cusp in local coordinates",
         D.subs(c, b*lam).subs(lam, -q**3)-(3*r*q-b*q**3))
    zero("sharp minimum squared radius", norm(3*A*q-B*q**3)
         - (3*A-B)**2-6*A*B*(1-re(q**2)))
    P0 = oval(s.Integer(-1))
    check("forbidden point lies on oval", P0 == -R(5, 2))
    distance2 = s.expand((P0-C)*s.conjugate(P0-C))
    check("both branches excluded", (3*B+A)**2 == R(49, 16)
          < distance2 == R(65, 16) < (3*A-B)**2 == R(121, 16))


if __name__ == "__main__":
    placement()
    contacts()
    classification()
    print(f"{count} exact checks passed.")
