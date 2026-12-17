"""Eq.(1), caustic, isogonal formula z+w+lam*conj(z w)=x, Conjecture 1 (Simson lines through W)."""
import numpy as np, sys
sys.path.insert(0, '.')
from common import *
rng = np.random.default_rng(1)
cases = [(0.62+0.16j, 0.21+0.25j), (0.3-0.2j, -0.1+0.4j), (0.5, 0.5), (0.4, 0), (0.05+0.7j, -0.3-0.2j)]
worst = dict(cauchy=0, iso=0, simson=0, Wfoot=0, circle=0, wind=0)
for f, g in cases:
    S, P = f+g, f*g
    prods = []
    for lam in np.exp(2j*np.pi*rng.random(40)):
        V = triangle(lam, f, g)
        # sides tangent to a fixed ellipse with foci f,g: product of distances is b^2, both foci same side
        for i in range(3):
            l = line_through(V[i], V[(i+1)%3])
            df = l @ [f.real, f.imag, 1]; dg = l @ [g.real, g.imag, 1]
            prods.append(df*dg)
        # isogonal formula with a random interior point
        z = from_bary(rng.random(3)+0.1, V); w = isogonal(z, V)
        worst['iso'] = max(worst['iso'], abs(z + w + lam*np.conj(z*w) - V.sum()))
        # Simson lines of random p pass through W
        for p in np.exp(2j*np.pi*rng.random(3)):
            feet = []
            for i in range(3):
                a, b = V[i], V[(i+1)%3]
                u = (b-a)/abs(b-a); feet.append(a + u*np.real(np.conj(u)*(p-a)))
            W = (S + p - P/p)/2
            l = line_through(feet[0], feet[1])
            worst['simson'] = max(worst['simson'], abs(l @ [feet[2].real, feet[2].imag, 1]), abs(l @ [W.real, W.imag, 1]))
            # projection of p onto Simson line lies on circle with diameter pW
            n = l[:2]; d = l @ [p.real, p.imag, 1]; proj = p - d*complex(n[0], n[1])
            worst['circle'] = max(worst['circle'], abs(abs(proj - (p+W)/2) - abs(p-W)/2))
    prods = np.array(prods)
    worst['cauchy'] = max(worst['cauchy'], np.ptp(prods)/abs(prods.mean()))
    assert (prods > 0).all()
    # winding number of lambda(a) is 3
    th = np.linspace(0, 2*np.pi, 20001); a = np.exp(1j*th)
    lam = a*(a-f)*(a-g)/((1-np.conj(f)*a)*(1-np.conj(g)*a))
    worst['wind'] = max(worst['wind'], abs(np.sum(np.diff(np.unwrap(np.angle(lam))))/(2*np.pi) - 3))
    # W locus ellipse centred M, semiaxes (1+-|P|)/2
    p = np.exp(1j*th); Wd = (S + p - P/p)/2 - S/2
    print(f"f={f}, g={g}: |W-M| range [{abs(Wd).min():.6f}, {abs(Wd).max():.6f}] vs (1-|P|)/2={(1-abs(P))/2:.6f}, (1+|P|)/2={(1+abs(P))/2:.6f}")
for k, v in worst.items():
    print(f"max error {k}: {v:.2e}")
