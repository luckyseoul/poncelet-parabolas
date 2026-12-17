"""Independent numeric tools: triangles from the Blaschke family, barycentrics, conics, foci."""
import numpy as np

def triangle(lam, f, g):
    S, P = f + g, f * g
    x = S + lam * np.conj(P); y = P + lam * np.conj(S)
    r = np.roots([1, -x, y, -lam])
    r = r / abs(r)  # roots are on the unit circle; normalise rounding
    return np.array(sorted(r, key=np.angle))

def tri_from_vertex(a, f, g):
    lam = a * (a - f) * (a - g) / ((1 - np.conj(f) * a) * (1 - np.conj(g) * a))
    return triangle(lam, f, g), lam

def bary(z, V):
    A, B, C = V
    T = np.array([[A.real, B.real, C.real], [A.imag, B.imag, C.imag], [1, 1, 1]])
    return np.linalg.solve(T, np.array([z.real, z.imag, 1.0]))

def from_bary(b, V):
    b = np.asarray(b, dtype=complex); return (b[0]*V[0] + b[1]*V[1] + b[2]*V[2]) / b.sum()

def sides2(V):
    A, B, C = V
    return np.array([abs(B-C)**2, abs(C-A)**2, abs(A-B)**2])

def isogonal(z, V):
    b = bary(z, V); s = sides2(V); return from_bary(s / b, V)

def isotomic(z, V):
    b = bary(z, V); return from_bary(1.0 / b, V)

def conic_through(pts):
    M = np.array([[x*x, x*y, y*y, x, y, 1.0] for x, y in ((p.real, p.imag) for p in pts)])
    c = np.linalg.svd(M)[2][-1]
    A, B, C, D, E, F = c
    return np.array([[A, B/2, D/2], [B/2, C, E/2], [D/2, E/2, F]])

def conic_from_bary(Mb, V):
    A, B, C = V
    T = np.array([[A.real, B.real, C.real], [A.imag, B.imag, C.imag], [1, 1, 1]])
    Ti = np.linalg.inv(T); return Ti.T @ Mb @ Ti

def parabola_focus(Cm):
    D = np.linalg.inv(Cm); D = D / np.abs(D).max()
    w = (D[0,0] - D[1,1] + 2j*D[0,1]) / (2*(D[0,2] + 1j*D[1,2]))
    return w, D[2,2]   # D33 ~ 0 for a parabola

def polar(Cm, z):
    l = Cm @ np.array([z.real, z.imag, 1.0]); return l / np.hypot(l[0], l[1])  # a x + b y + c = 0, unit normal

def line_through(z1, z2):
    l = np.cross([z1.real, z1.imag, 1], [z2.real, z2.imag, 1]); return l / np.hypot(l[0], l[1])

def meet(l1, l2):
    p = np.cross(l1, l2); return complex(p[0]/p[2], p[1]/p[2])

def dual_conic_through_lines(lines):
    M = np.array([[a*a, 2*a*b, b*b, 2*a*c, 2*b*c, c*c] for a, b, c in lines])
    d = np.linalg.svd(M)[2][-1]; s = np.linalg.svd(M)[1]
    D = np.array([[d[0], d[1], d[3]], [d[1], d[2], d[4]], [d[3], d[4], d[5]]])
    return D, s[-1] / s[-2]

def focus_from_dual_parabola(D):
    D = D / np.abs(D).max()
    return (D[0,0] - D[1,1] + 2j*D[0,1]) / (2*(D[0,2] + 1j*D[1,2])), D[2,2]

def min_implicit_degree(pts, maxdeg=8, tol=1e-9):
    """Smallest d with a nonzero polynomial of degree d vanishing on pts; returns (d, kernel dim, ratio)."""
    pts = np.asarray(pts); c = pts.mean(); sc = np.abs(pts - c).max(); q = (pts - c) / sc
    out = []
    for d in range(1, maxdeg + 1):
        mons = [(i, j) for i in range(d+1) for j in range(d+1-i)]
        M = np.array([[ (z.real**i) * (z.imag**j) for i, j in mons] for z in q])
        M = M / np.linalg.norm(M, axis=0)
        s = np.linalg.svd(M, compute_uv=False)
        rel = s / s[0]
        k = int((rel < tol).sum())
        out.append((d, k, rel[-1], rel[-k-1] if k < len(rel) else None))
        if k > 0:
            return d, k, out
    return None, 0, out

def bary_line(z1, z2, V):
    return np.cross(bary(z1, V), bary(z2, V))

def isogonal_circumconic(z1, z2, V):
    """Exact isogonal image of the line z1z2: u a^2 bc + v b^2 ca + w c^2 ab = 0 (barycentric matrix)."""
    u, v, w = bary_line(z1, z2, V) * sides2(V)
    Mb = np.array([[0, w/2, v/2], [w/2, 0, u/2], [v/2, u/2, 0]])
    return conic_from_bary(Mb, V)

def isotomic_circumconic(z1, z2, V):
    u, v, w = bary_line(z1, z2, V)
    Mb = np.array([[0, w/2, v/2], [w/2, 0, u/2], [v/2, u/2, 0]])
    return conic_from_bary(Mb, V)

def perspector(V, Cm):
    T = [polar(Cm, v) for v in V]
    Q = [meet(T[1], T[2]), meet(T[2], T[0]), meet(T[0], T[1])]
    return meet(line_through(V[0], Q[0]), line_through(V[1], Q[1])), meet(line_through(V[0], Q[0]), line_through(V[2], Q[2]))
def center_of_conic(Cm):
    return complex(*np.linalg.solve(Cm[:2, :2], -Cm[:2, 2]))
