"""Challenge 6: exact degree of the centre path (7), pole/residue signs on a grid of r, r=0 case."""
import numpy as np, sympy as sp, sys
sys.path.insert(0, '.')
from common import *
t, z, w = sp.symbols('t z w')
def two_C(r, fam, tt):
    v = r*r; s = tt + 1/tt; sinth = (tt - 1/tt)/(2*sp.I)
    if fam == 'MacBeath':
        K0 = (v+3)/(2*r); h = [(3-v)/r, (v+9)/(3*r)]
        A = [(9-v)*(1-v)/(4*v), (9-v)**2/(36*v)]; B = [3*(1-v)/(4*r), (9-v)/(12*r)]
    else:
        K0 = (2*v**3 - 17*v**2 + 36*v + 27)/(12*r*(3-v)); h = [(v+3)/(2*r), (v*v - 2*v + 9)/(2*r*(3-v))]
        A = [(9-v)*(1-v)**2/(16*v), (9-v)**2*(1-v)**2*(v+3)/(48*v*(3-v)**2)]
        B = [(1-v)*(3-v)/(8*r), (9-v)*(1-v)/(24*r)]
    return K0 + sum((A[j] + 2*sp.I*B[j]*sinth)/(s - h[j]) for j in range(2)), h, A, B
for fam in ('MacBeath', 'bicentric'):
    for r in (sp.Rational(11, 20), sp.Rational(3, 10)):
        R, _, _, _ = two_C(r, fam, t)
        Rb = sp.conjugate(R).subs(sp.conjugate(t), 1/t)
        n1, d1 = sp.fraction(sp.together(R)); n2, d2 = sp.fraction(sp.together(Rb))
        res = sp.resultant(sp.expand(n1 - z*d1), sp.expand(n2 - w*d2), t)
        fac = [(sp.Poly(f, z, w).total_degree(), m) for f, m in sp.factor_list(sp.Poly(res, z, w))[1] if sp.Poly(f, z, w).total_degree() > 0]
        print(f"{fam} r={r}: implicit factors (degree, multiplicity) {fac}")
bad = []
for fam in ('MacBeath', 'bicentric'):
    for r in np.linspace(0.005, 0.995, 199):
        _, h, A, B = two_C(r, fam, sp.Integer(2))
        h = [float(x) for x in h]
        if not (min(h) > 2 and abs(h[0]-h[1]) > 1e-12 and min(map(float, A)) > 0 and min(map(float, B)) > 0): bad.append((fam, r))
print("grid r in (0,1): poles distinct and >2, residues positive except at:", bad)
rng = np.random.default_rng(5)
mx = 0
for p in np.exp(2j*np.pi*rng.random(4)):
    for lam in np.exp(2j*np.pi*rng.random(5)):
        V = triangle(lam, 0, 0); Cm = isogonal_circumconic(p, p+1j*p, V)
        T = [polar(Cm, v) for v in V]; Q = meet(T[1], T[2])
        Pi = meet(line_through(V[0], Q), line_through(V[1], meet(T[2], T[0])))
        mx = max(mx, abs(Pi + p/2))
print(f"r=0: max |Pi + p/2| = {mx:.2e}")
