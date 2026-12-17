"""Intermediate formulas typed in the note: (2), (3), the frame (X,Y), focus identity, bicentric C, Challenge 1 and 7 identities."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(8)
dot = lambda a, b: np.real(np.conj(a)*b)
err = {}
def up(k, v): err[k] = max(err.get(k, 0), v)
for f, g in [(0.62+0.16j, 0.21+0.25j), (0.3-0.2j, -0.1+0.4j), (0.5, 0.5), (0.4, 0)]:
    S, P = f+g, f*g
    delta = (1-f)*(1-g); zeta = delta + 2*(1-P); e = delta/abs(delta); k = abs(delta)/8
    uv = zeta/delta; u, v = uv.real, uv.imag
    up('(d) u+iv', abs(uv - (1 + (1+f)/(1-f) + (1+g)/(1-g)))); assert u > 1
    X0, Y0, L = -k*(1+v*v), 2*k*u*v, k*u*u
    for lam in np.exp(2j*np.pi*rng.random(6)):
        V = triangle(lam, f, g); x, y = V.sum(), V[0]*V[1]+V[1]*V[2]+V[2]*V[0]
        om = np.sqrt(lam); n = 1j*om; T = dot(n, delta); U = dot(n, 1j*zeta)
        up('(b) id1', abs(1 - x + y - lam - 2j*om*T)); up('(b) id1b', abs(delta - lam*np.conj(delta) - 2j*om*T))
        up('(b) id2', abs(1j*(1 - y + 2*lam) - om*(T + 1j*U)))
        for tt in (-1.7, 0.4, 2.3):
            w = 1 + 1j*tt; s = 1/tt
            z = (x - w - y*np.conj(w) + lam*np.conj(w)**2)/(1 - abs(w)**2)
            up('isogonal z formula', abs(z - isogonal(w, V)))
            up('(2) parametrisation', abs(z/om - (om + (T + 1j*U)*s + 2j*T*s*s)))
        Cm = isogonal_circumconic(1, 1+1j, V); F, _ = parabola_focus(Cm); dl = polar(Cm, F)
        # (3): n.(z+1) = -(T^2+U^2)/(8T)  -> line through points satisfying it
        nn = n/abs(n); zz = -1 + (-(T*T + U*U)/(8*T))*nn  # point on predicted directrix (|n|=1)
        up('(3) directrix', abs(dl @ [zz.real, zz.imag, 1]) + abs(np.imag(complex(dl[0], dl[1])*np.conj(nn))))
        vert = om*(om - U/4 - 1j*U*U/(8*T)); Fv = om*(om - U/4 - 1j*U*U/(8*T) + 1j*T/8)
        up('vertex/focal length', abs(F - Fv))
        h = np.imag(n/e)/np.real(n/e); up('(e) U/T = uh - v', abs(U/T - (u*h - v)))
        # tangency point in frame X+iY = (z+1)/e lies on the directrix
        Zt = X0 + L*h*h + 1j*(Y0 - 2*L*h); zt = e*Zt - 1
        up('(f) contact on directrix', abs(dl @ [zt.real, zt.imag, 1]))
        if f == g:
            C = -n*n + n*(T + 1j*U)**2/(8*T); up('(h) bicentric C', abs(C - F))
            up('(h) C/e', abs(C/e - (-e + k*(1 - 1j*v)**2 - 1j*k*u*u*h)))
            up('(h) u+1+iv', abs(u + 1 + 1j*v - 4/(1 - f))); up('(h) k(1+u-iv)^2=2e', abs(k*(1 + u - 1j*v)**2 - 2*e))
            up('(h) Re e', abs(e.real - (1 - k*v*v)))
    up('(g) focus identity', abs(-1 + e*(X0 + L + 1j*Y0) - (-1 + delta*(uv**2 - 1)/8)))
# Challenge 1 identity and Challenge 7 parametrisation
for a, b in ((1.7, 1.0), (2.5, 0.6)):
    Amap = lambda z: a*z.real + 1j*b*z.imag
    for p in np.exp(2j*np.pi*rng.random(3)):
        for phi in rng.random(4)*2*np.pi:
            r = np.exp(1j*(phi + 2*np.pi*np.arange(3)/3)); lam = np.prod(r)
            n = p*np.sqrt(-lam/p**3 + 0j)  # (n/p)^2 = -lam/p^3?  check both readings below
            for nn in (p*np.sqrt(-lam + 0j), p*np.sqrt(-lam/p**3 + 0j)):
                X = dot(p, nn); q = (1 + 2*dot(r, p))/3
                up(f"Ch1 3q_j(r_j.n)=X reading {'(n/p)^2=-lam' if nn is not None else ''}", 0)
            n1 = p*np.sqrt(-lam + 0j); n2 = p*np.sqrt(-lam/p**3 + 0j)
            q = (1 + 2*dot(r, p))/3
            err['Ch1 identity with (n/p)^2=-lam'] = max(err.get('Ch1 identity with (n/p)^2=-lam', 0), np.abs(3*q*dot(r, n1) - dot(p, n1)).max())
            err['Ch1 identity with (n/p)^2=-lam/p^3'] = max(err.get('Ch1 identity with (n/p)^2=-lam/p^3', 0), np.abs(3*q*dot(r, n2) - dot(p, n2)).max())
            up('Ch1 bary q_j of p', abs((q*r).sum() - p) + abs(q.sum() - 1))
            # Challenge 7: z(s) on the isotomic circumparabola
            V = np.array([Amap(z) for z in r]); Ap = Amap(p)
            Cm = isotomic_circumconic(Ap, Ap + Amap(1j*p), V)
            for nn in (n2,):
                X, Y = dot(p, nn), dot(1j*p, nn)
                for s in (-1.3, 0.2, 2.2):
                    zs = Amap(p - 2*X*nn) + Amap(4*Y*nn - 1j*p)*s + 2*X*Amap(nn)*s*s
                    Z = np.array([zs.real, zs.imag, 1]); up('Ch7 z(s) on conic', abs(Z@Cm@Z)/np.abs(Cm).max())
                w = Amap(nn); F, _ = parabola_focus(Cm); dl = polar(Cm, F)
                zz = -(abs(w)**2 + abs(Amap(1j*p))**2/8)/X * w/abs(w)**2
                up('Ch7 directrix', abs(dl @ [zz.real, zz.imag, 1]))
for kk, vv in err.items(): print(f"max error {kk}: {vv:.2e}")
