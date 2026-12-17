"""Challenge 6: perspector of isogonal circumparabolas, centre formula (6), table (7), Brocard family."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(4)
def local_ND(lam, S, P, p):
    x = S/p + lam*p*p*np.conj(P); y = P/p**2 + lam*p*np.conj(S)
    D2 = 2*(x*x - 3*y - x*y + 9*lam + y*y - 3*x*lam)
    N = x*y - 9*lam + 12*x*lam - 4*y*y + x*y*y - 4*x*x*lam + 3*y*lam
    return N, D2
def coeffs(fun, deg):
    ls = np.array([0, 1, -1, 2, 0.5j, 3])[:deg+2]
    vals = np.array([fun(l) for l in ls])
    Vd = np.vander(ls, deg+1, increasing=True)
    return np.linalg.lstsq(Vd, vals, rcond=None)[0]
def C6(S, P, p):
    n = coeffs(lambda l: local_ND(l, S, P, p)[0], 3); dd = coeffs(lambda l: local_ND(l, S, P, p)[1]/2, 2)
    u, w_, t_, cub = n; d, e, dbar = dd
    return p*(e*w_ - 2*np.conj(d)*u - 2*d*t_)/(2*(e*e - 4*abs(d)**2)), cub, abs(dbar - np.conj(d)), (u, w_, t_), (d, e, dbar)
def table(r, fam, p):
    v = r*r; th = np.angle(p); s = 2*np.cos(th)
    if fam == 'MacBeath':
        K0 = (v+3)/(2*r); h = [(3-v)/r, (v+9)/(3*r)]
        A = [(9-v)*(1-v)/(4*v), (9-v)**2/(36*v)]; B = [3*(1-v)/(4*r), (9-v)/(12*r)]
    else:
        K0 = (2*v**3 - 17*v**2 + 36*v + 27)/(12*r*(3-v)); h = [(v+3)/(2*r), (v*v - 2*v + 9)/(2*r*(3-v))]
        A = [(9-v)*(1-v)**2/(16*v), (9-v)**2*(1-v)**2*(v+3)/(48*v*(3-v)**2)]
        B = [(1-v)*(3-v)/(8*r), (9-v)*(1-v)/(24*r)]
    return K0 + sum((A[j] + 2j*B[j]*np.sin(th))/(s - h[j]) for j in range(2)), h, A, B
err = dict(persp_formula=0, center6=0, table7=0, cubic=0, conj=0, det=0)
for fam in ('MacBeath', 'bicentric'):
    for r in (0.3, 0.55, 0.8):
        f, g = (r, 0.0) if fam == 'MacBeath' else (r, r)
        S, P = f+g, f*g
        dets = []
        for p in np.exp(2j*np.pi*rng.random(5)):
            pts = []
            for lam in np.exp(2j*np.pi*rng.random(12)):
                V = triangle(lam, f, g)
                if min(abs(V-p)) < 1e-3: continue
                Pi1, Pi2 = perspector(V, isogonal_circumconic(p, p+1j*p, V))
                assert abs(Pi1-Pi2) < 1e-8
                N, D2 = local_ND(lam/p**3, S, P, p)
                err['persp_formula'] = max(err['persp_formula'], abs(Pi1 - p*N/D2))
                pts.append(Pi1)
            Cm = conic_through(pts[:5]); assert np.linalg.det(Cm[:2, :2]) > 0
            for q in pts[5:]:
                X = np.array([q.real, q.imag, 1]); assert abs(X@Cm@X) < 1e-8*np.abs(Cm).max()
            cen = center_of_conic(Cm)
            Cf, cub, cj, nrow, drow = C6(S, P, p)
            err['center6'] = max(err['center6'], abs(cen - Cf)); err['cubic'] = max(err['cubic'], abs(cub)); err['conj'] = max(err['conj'], cj)
            T7, h, A, B = table(r, fam, p)
            err['table7'] = max(err['table7'], abs(2*Cf - T7))
            u, w_, t_ = nrow; d, e, dbar = drow
            det = np.linalg.det(np.array([[u, w_, t_], [d, e, dbar], [np.conj(t_), np.conj(w_), np.conj(u)]]))
            v = r*r; s = 2*np.cos(np.angle(p))
            pred = v*(v-9)*(2*r*s - v - 3)**2 if fam == 'MacBeath' else 2*v*(v-9)*(v-1)**3*(r*s-2)*(r*s+v-3)**2
            dets.append(det/pred)
        print(f"{fam} r={r}: det/predicted over 5 tangents = {np.round(dets, 6)}; poles h={np.round(h,4)}, A>0:{all(a>0 for a in A)}, B>0:{all(b>0 for b in B)}")
for k, v in err.items(): print(f"max error {k}: {v:.2e}")
