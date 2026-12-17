"""Exact implicit degrees for Challenges 3, 4 (Z, B) and 5 (F*) via resultants in z, zbar (sympy)."""
import sympy as sp
t, z, w = sp.symbols('t z w')
def implicit(Rz, Rw):
    n1, d1 = sp.fraction(sp.together(Rz)); n2, d2 = sp.fraction(sp.together(Rw))
    r = sp.resultant(sp.expand(n1 - z*d1), sp.expand(n2 - w*d2), t)
    fac = sp.factor_list(sp.Poly(r, z, w))[1]
    return [(sp.Poly(f, z, w).total_degree(), m) for f, m in fac if sp.Poly(f, z, w).total_degree() > 0]
for c in (sp.Rational(1, 5), sp.Rational(9, 20), sp.Rational(7, 10)):
    K = (1 - c**2)**2/8
    Z = lambda E: -E + K*E**3*(1 + c**2 + 2*c*E)/((E + c)**2*(1 + c*E)**2)
    H = lambda E: -1 + K/((1 + c*E)*(1 + c/E))
    def B(E):
        p = (E + c)/(1 + c*E)
        return 2*p*E*(p*H(E) - E)/(p*p - E*E)
    print(f"c={c}: Z factors (degree, mult) {implicit(Z(t), Z(1/t))}; B factors {implicit(B(t), B(1/t))}")
for f, g in [(sp.Rational(3, 5), -sp.Rational(3, 10)), (sp.Rational(3, 10) - sp.I/5, -sp.Rational(1, 10) + 2*sp.I/5)]:
    M = (f + g)/2
    F = lambda p, f, g, M: M + (f - g)**2*p/(2*(p - f)*(p - g))
    print(f"f={f}, g={g}: F* factors {implicit(F(t, f, g, M), F(1/t, sp.conjugate(f), sp.conjugate(g), sp.conjugate(M)))}")
