"""Challenges 3 and 4 (bicentric f=g=c): focus line (5), envelope Z(E), intersection B(p). Exact degrees: c3b_degrees_exact.py."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(3)
err = dict(line=0, Hform=0, env=0, Bform=0)
for c in (0.0, 0.2, 0.45, 0.7):
    K = (1-c*c)**2/8
    for p in np.exp(2j*np.pi*rng.random(5)):
        E = (p-c)/(1-c*p); H = -1 + abs(p-c)**2/8
        err['Hform'] = max(err['Hform'], abs(H - (-1 + K/abs(1+c*E)**2)), abs(abs(E)-1))
        for lam in np.exp(2j*np.pi*rng.random(10)):
            V = triangle(lam, c, c)
            if min(abs(V-p)) < 1e-3: continue
            F, _ = parabola_focus(isogonal_circumconic(p, p+1j*p, V))
            err['line'] = max(err['line'], abs(np.real(np.conj(E)*F) - H))
    if c > 0:
        Hf = lambda E: -1 + K/abs(1+c*E)**2
        for th in rng.random(20)*2*np.pi:
            E = np.exp(1j*th)
            Z = -E + K*E**3*(1+c*c+2*c*E)/((E+c)**2*(1+c*E)**2)
            h = 1e-5; E1, E2 = np.exp(1j*(th-h)), np.exp(1j*(th+h))
            l1 = np.array([E1.real, E1.imag, -Hf(E1)]); l2 = np.array([E2.real, E2.imag, -Hf(E2)])
            err['env'] = max(err['env'], abs(meet(l1, l2) - Z))
            p = (E + c)/(1 + c*E)   # tangent point giving normal E
            B = 2*p*E*(p*Hf(E) - E)/(p*p - E*E)
            lt = np.array([p.real, p.imag, -1.0])
            err['Bform'] = max(err['Bform'], abs(meet(np.array([E.real, E.imag, -Hf(E)]), lt) - B))
        th = np.linspace(0, 2*np.pi, 500, endpoint=False); E = np.exp(1j*th)
        Z = -E + K*E**3*(1+c*c+2*c*E)/((E+c)**2*(1+c*E)**2)
        p = (E + c)/(1 + c*E); B = 2*p*E*(p*Hf(E) - E)/(p*p - E*E)
        ok = abs(p*p - E*E) > 1e-2
        # exact degrees of Z and B are in c3b_degrees_exact.py (floating-point
        # degree detection is unreliable at degree 6)
    else:
        print(f"c=0: K={K}, H=-7/8 constant -> envelope circle radius {1-K}")
for k, v in err.items(): print(f"max error {k}: {v:.2e}")
