"""Conjecture 2 (directrix envelope is a parabola), its explicit form, focus (4), axes through A(p), Challenge 5 degrees."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(2)
cases = [(0.62+0.16j, 0.21+0.25j), (0.3-0.2j, -0.1+0.4j), (0.5, 0.5), (0.4, 0), (0.05+0.7j, -0.3-0.2j), (0.6, -0.3)]
err = dict(parab=0, isodual=0, focus=0, axisA=0, explicit=0, prop=0)
def circumparabola(V, p):
    # isogonal images of 5 points on the tangent at p
    return isogonal_circumconic(p, p + 1j*p, V)
for f, g in cases:
    S, P = f+g, f*g; M = S/2
    for p in np.exp(2j*np.pi*rng.random(4)):
        lines = []; Ap = (p + S + P/p)/4
        for lam in np.exp(2j*np.pi*rng.random(14)):
            V = triangle(lam, f, g)
            if min(abs(V-p)) < 1e-3: continue
            Cm = circumparabola(V, p)
            # it passes through vertices
            for v in V:
                X = np.array([v.real, v.imag, 1]); err['prop'] = max(err['prop'], abs(X@Cm@X)/np.abs(Cm).max())
            F, d33 = parabola_focus(Cm); err['parab'] = max(err['parab'], abs(d33))
            dl = polar(Cm, F); lines.append(dl)
            # axis through focus perpendicular to directrix passes through A(p)
            nrm = complex(dl[0], dl[1]); axis_dir = nrm
            err['axisA'] = max(err['axisA'], abs(np.imag((Ap - F)*np.conj(axis_dir)))/abs(Ap-F))
            # explicit envelope: frame p=1
            fr, gr = f/p, g/p; Pr = fr*gr
            delta = (1-fr)*(1-gr); zeta = delta + 2*(1-Pr); e = delta/abs(delta); k = abs(delta)/8
            uv = zeta/delta; u, v = uv.real, uv.imag
            X0, Y0, L = -k*(1+v*v), 2*k*u*v, k*u*u
            # directrix line in rotated frame: points z' = z/p; frame coords Z = (z'+1)/e
            # take two points of directrix, map, then test tangency to (Y-Y0)^2 = 4L(X-X0)
            n = complex(dl[0], dl[1]); z0 = -dl[2]*n; z1 = z0 + 1j*n
            Z0 = (z0/p + 1)/e; Z1 = (z1/p + 1)/e
            # parabola as conic in (X,Y): Y^2 - 2Y0 Y + Y0^2 - 4L X + 4L X0 = 0
            Cp = np.array([[0, 0, -2*L], [0, 1, -Y0], [-2*L, -Y0, Y0*Y0 + 4*L*X0]])
            l = line_through(Z0, Z1)
            err['explicit'] = max(err['explicit'], abs(l @ np.linalg.inv(Cp) @ l) / np.abs(np.linalg.inv(Cp)).max())
        D, ratio = dual_conic_through_lines(lines)
        Fs, d33 = focus_from_dual_parabola(D)
        F4 = M + (f-g)**2*p/(2*(p-f)*(p-g))
        err['isodual'] = max(err['isodual'], ratio, abs(d33))
        err['focus'] = max(err['focus'], abs(Fs - F4))
for k, v in err.items(): print(f"max error {k}: {v:.2e}")
# Challenge 5 degree of F*(p)
for f, g in [(0.62+0.16j, 0.21+0.25j), (0.3-0.2j, -0.1+0.4j), (0.4, 0), (0.5, 0.5), (0.6, -0.3), (0.2+0.3j, 0.2+0.3j)]:
    th = np.linspace(0, 2*np.pi, 400, endpoint=False); p = np.exp(1j*th)
    F = (f+g)/2 + (f-g)**2*p/(2*(p-f)*(p-g))
    if np.ptp(abs(F)) < 1e-12 and np.ptp(F.real) < 1e-12: print(f"f={f}, g={g}: F* is the single point {F[0]:.6f}"); continue
    d, k, _ = min_implicit_degree(F, 6)
    print(f"f={f}, g={g}: F*(p) locus minimal implicit degree {d} (kernel dim {k})")
