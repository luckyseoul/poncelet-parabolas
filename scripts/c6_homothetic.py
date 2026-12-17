"""Challenges 1, 2, 7 (homothetic family): inparabolas with Brianchon point Ap, vertex tangents, isotomic circumparabolas."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(7)
err = dict(parab=0, concur=0, focuscircle=0, vertextan=0, circlecase=0, iso_parab=0, iso_dual=0, iso_focus=0, iso_parallel=0, center_ellipse=0)
Amap = lambda z, a, b: a*z.real + 1j*b*z.imag
def vertex_tangent(Cm):
    F, _ = parabola_focus(Cm); dl = polar(Cm, F)
    n = complex(dl[0], dl[1]); dist = dl @ [F.real, F.imag, 1]
    Vx = F - dist*n/2   # vertex = midpoint of focus and its foot on directrix
    return n, np.real(np.conj(n)*Vx), F, dl
for a, b in ((1.7, 1.0), (1.2, 0.9), (2.5, 0.6), (1.3, 1.3)):
    for p in np.exp(2j*np.pi*rng.random(4)):
        Ap = Amap(p, a, b); d0 = p.real/a + 1j*p.imag/b
        Xc = Ap - (a*a + b*b)*d0/2; Oc = Ap + (b*b - a*a)*np.conj(d0)/4
        foci = []
        for phi in rng.random(8)*2*np.pi:
            V = np.array([Amap(np.exp(1j*(phi + 2*np.pi*k/3)), a, b) for k in range(3)])
            u, v, w = bary(Ap, V)
            Mb = np.array([[1/u**2, -1/(u*v), -1/(u*w)], [-1/(u*v), 1/v**2, -1/(v*w)], [-1/(u*w), -1/(v*w), 1/w**2]])
            Cm = conic_from_bary(Mb, V)
            F, d33 = parabola_focus(Cm); err['parab'] = max(err['parab'], abs(d33))
            n, Hv, F, dl = vertex_tangent(Cm); foci.append(F)
            err['concur'] = max(err['concur'], abs(dl @ [Xc.real, Xc.imag, 1]))
            m = n
            Hpred = np.real(np.conj(m)*Ap) - 0.5*np.real(np.conj(m)*d0)*(a*a*m.real**2 + b*b*m.imag**2)
            err['vertextan'] = max(err['vertextan'], abs(Hv - Hpred))
            if a == b: err['circlecase'] = max(err['circlecase'], abs(np.real(np.conj(m)*(a*p/2)) - Hv))
        rads = abs(np.array(foci) - Oc); err['focuscircle'] = max(err['focuscircle'], np.ptp(rads))
        cen_pred = p.real*(3*a*a + b*b)/(4*a) + 1j*p.imag*(3*b*b + a*a)/(4*b)
        err['center_ellipse'] = max(err['center_ellipse'], abs(Oc - cen_pred))
        # Challenge 7: isotomic images of the tangent to the outer ellipse at Ap
        tang = Amap(1j*p, a, b); lines = []
        for phi in rng.random(14)*2*np.pi:
            V = np.array([Amap(np.exp(1j*(phi + 2*np.pi*k/3)), a, b) for k in range(3)])
            Cm = isotomic_circumconic(Ap, Ap + tang, V)
            F, d33 = parabola_focus(Cm); err['iso_parab'] = max(err['iso_parab'], abs(d33))
            lines.append(polar(Cm, F))
        D, ratio = dual_conic_through_lines(lines); Fs, d33 = focus_from_dual_parabola(D)
        err['iso_dual'] = max(err['iso_dual'], ratio, abs(d33))
        Fp = (a*a - b*b)/8*(p.real/a - 1j*p.imag/b)
        err['iso_focus'] = max(err['iso_focus'], abs(Fs - Fp))
        if a != b:
            Cenv = np.linalg.inv(D); dl = polar(Cenv, Fs); nd = complex(dl[0], dl[1])
            err['iso_parallel'] = max(err['iso_parallel'], abs(np.real(np.conj(nd)*tang))/abs(tang))
for k, v in err.items(): print(f"max error {k}: {v:.2e}")
