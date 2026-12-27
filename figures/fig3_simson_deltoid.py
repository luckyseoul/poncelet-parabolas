"""Figure 3 (v2): Simson lines of the inparabolas over the homothetic family envelop a Steiner deltoid (Theorem 7).
Run: python3 fig3_simson_deltoid.py (numpy, matplotlib)."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, os
NAVY, TEAL, RED, GRAY = '#103449', '#006862', '#C0392B', '#B8C4CC'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
here = os.path.dirname(os.path.abspath(__file__))
def dot(u, v): return (np.conj(u)*v).real
def Am(a, b, z): return a*z.real + 1j*b*z.imag
th = np.linspace(0, 2*np.pi, 721); circ = np.exp(1j*th)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.5))
for ax, (a, b, phi) in zip(axs, [(1.0, 0.55, 0.9), (1.0, 0.75, 2.4)]):
    p = np.exp(1j*phi); Ap = Am(a, b, p); d0 = p.real/a + 1j*p.imag/b
    z0 = Ap - (a*a+b*b)/4*d0 - (a*a-b*b)/8*np.conj(d0); rho = (a*a-b*b)*abs(d0)/8; psi = np.angle(d0)
    ax.plot(*np.c_[Am(a, b, circ).real, Am(a, b, circ).imag].T, color=NAVY, lw=1.1)
    ax.plot(*np.c_[Am(a, b, circ/2).real, Am(a, b, circ/2).imag].T, color=TEAL, lw=1.2)
    for t in np.linspace(0, np.pi, 24, endpoint=False):  # normals m and -m give the same line
        m = np.exp(1j*t)
        H = dot(m, z0) - rho*np.cos(3*np.angle(m) - psi)
        foot = m*H; u = 1j*m
        ax.plot([(foot-1.6*u).real, (foot+1.6*u).real], [(foot-1.6*u).imag, (foot+1.6*u).imag], color=GRAY, lw=.5, zorder=1)
    m = circ; H = dot(m, z0) - rho*np.cos(3*th - psi); Hp = dot(1j*m, z0) + 3*rho*np.sin(3*th - psi)
    z = m*(H + 1j*Hp); ax.plot(z.real, z.imag, color=RED, lw=1.5, zorder=3)
    V = Am(a, b, np.exp(1j*(0.4 + 2*np.pi*np.arange(4)/3))); ax.plot(V.real, V.imag, color='#2E5E8C', lw=.9)
    ax.plot([Ap.real], [Ap.imag], 'o', color=NAVY, ms=3.5); ax.text(Ap.real+.04, Ap.imag+.04, 'Ap', color=NAVY, style='italic')
    ax.plot([z0.real], [z0.imag], 'o', color=RED, ms=3); ax.text(z0.real+.03, z0.imag-.1, r'$z_0$', color=RED)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.2, 1.2); ax.set_ylim(-1.0, 1.0)
    ax.set_title(f'a = {a}, b = {b}', color=NAVY, fontsize=10, fontweight='bold')
fig.tight_layout()
for ext in ('pdf', 'png'): fig.savefig(os.path.join(here, f'fig3_simson_deltoid.{ext}'), dpi=200)
print('ok')
