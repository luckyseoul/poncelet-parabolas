"""Challenge 6, Brocard family: Brocard points, f+g and fg, perspector formula, centre formula and ellipse."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(6)
err = dict(brocard=0, persp=0, center=0, ellipse=0, normw=0)
for t in (0.45, 0.3+0.2j, -0.1+0.6j):
    rho = abs(t)**2; D0 = 1 + rho + rho*rho
    fpg = 3*t*(1+rho)/D0; fg = 3*t*t/D0
    f, g = np.roots([1, -fpg, fg])
    for mu in np.exp(2j*np.pi*rng.random(6)):
        rj = mu**(1/3)*np.exp(2j*np.pi*np.arange(3)/3)
        V = (rj + t)/(1 + np.conj(t)*rj)
        s2 = sides2(V)  # a^2, b^2, c^2 opposite V0, V1, V2
        b1 = from_bary([s2[0]*s2[2], s2[1]*s2[0], s2[2]*s2[1]], V)   # Brocard points: (c^2 a^2 : a^2 b^2 : b^2 c^2)
        b2 = from_bary([s2[0]*s2[1], s2[1]*s2[2], s2[2]*s2[0]], V)
        err['brocard'] = max(err['brocard'], abs(b1+b2-fpg), abs(b1*b2-fg))
        # same triangle from Blaschke family with lambda = product of vertices
        W = triangle(np.prod(V), f, g)
        err['brocard'] = max(err['brocard'], min(abs(np.sort_complex(W) - np.sort_complex(V)).max(), 1))
        dj = abs(1 + np.conj(t)*rj)**2
        for q in np.exp(2j*np.pi*rng.random(3)):
            p = (q + t)/(1 + np.conj(t)*q)
            wts = dj*abs(V - p)**2; wts = wts/wts.sum()
            err['normw'] = max(err['normw'], abs(wts - (2 - rj/q - q/rj)/6).max())
            Pi, _ = perspector(V, isogonal_circumconic(p, p+1j*p, V))
            Pif = t + (1-rho)*((2*np.conj(t)**2 + np.conj(t)/q)*mu - q)/(2*(1 + np.conj(t)**3*mu))
            err['persp'] = max(err['persp'], abs(Pi - Pif))
    for q in np.exp(2j*np.pi*rng.random(4)):
        p = (q + t)/(1 + np.conj(t)*q); pts = []
        for mu in np.exp(2j*np.pi*rng.random(7)):
            rj = mu**(1/3)*np.exp(2j*np.pi*np.arange(3)/3); V = (rj + t)/(1 + np.conj(t)*rj)
            pts.append(perspector(V, isogonal_circumconic(p, p+1j*p, V))[0])
        cen = center_of_conic(conic_through(pts[:5]))
        Cf = t*(1+rho)/D0 - (q + rho*t*t/q)/(2*D0)
        err['center'] = max(err['center'], abs(cen - Cf))
    th = np.linspace(0, 2*np.pi, 2000); q = np.exp(1j*th); C = t*(1+rho)/D0 - (q + rho*t*t/q)/(2*D0)
    d = abs(C - fpg/3)
    err['ellipse'] = max(err['ellipse'], abs(d.max() - (1+rho**2)/(2*D0)), abs(d.min() - (1-rho**2)/(2*D0)))
for k, v in err.items(): print(f"max error {k}: {v:.2e}")
