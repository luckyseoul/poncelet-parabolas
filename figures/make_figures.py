"""Figures for the note and README. Run: python3 make_figures.py (needs numpy, matplotlib; geom.py beside it)."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom import *
NAVY, TEAL, RED, GRAY, SLATE = '#103449', '#006862', '#C0392B', '#B8C4CC', '#496779'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
th = np.linspace(0, 2*np.pi, 721)
circ = np.exp(1j*th)
def caustic(f, g):
    V = triangle(1, f, g); l = line_through(V[0], V[1])
    b2 = (l @ [f.real, f.imag, 1])*(l @ [g.real, g.imag, 1]); c = abs(f-g)/2; a = np.sqrt(b2 + c*c)
    u = (g-f)/abs(g-f) if abs(g-f) > 0 else 1
    return (f+g)/2 + u*(a*np.cos(th) + 1j*np.sqrt(b2)*np.sin(th))
def P(ax, z, **k): ax.plot(np.real(z), np.imag(z), **k)
def dot(ax, z, lab, col, dx=.03, dy=.03, **k):
    ax.plot([z.real], [z.imag], 'o', color=col, ms=3.5, zorder=5); ax.text(z.real+dx, z.imag+dy, lab, color=col, fontsize=9, style='italic', **k)
def frame(ax, title):
    ax.set_aspect('equal'); ax.axis('off'); ax.set_title(title, color=NAVY, fontsize=10, fontweight='bold')

f, g, p = .62+.16j, .21+.25j, 1+0j
S, Pp = f+g, f*g; M = S/2; W = (S + p - Pp/p)/2

def fig1(path):
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
    ax = axs[0]; frame(ax, 'Simson lines through W')
    P(ax, circ, color=NAVY, lw=1.1); P(ax, caustic(f, g), color=TEAL, lw=1.4)
    P(ax, M + (circ - Pp/circ)/2, color=RED, lw=1.4)
    for lam in np.exp(2j*np.pi*np.arange(16)/16 + .1j):
        V = triangle(lam, f, g); a_, b_ = V[0], V[1]
        u = (b_-a_)/abs(b_-a_); foot = a_ + u*np.real(np.conj(u)*(p-a_))
        d = (foot - W)/abs(foot - W) if abs(foot-W) > 1e-9 else 1j
        P(ax, [W - 1.4*d, W + 1.4*d], color=GRAY, lw=.6, zorder=1)
    V = triangle(np.exp(2.2j), f, g); P(ax, np.r_[V, V[0]], color='#2E5E8C', lw=1)
    P(ax, (p+W)/2 + abs(p-W)/2*circ, color=SLATE, lw=.7, ls=':')
    dot(ax, W, 'W', RED); dot(ax, M, 'M', TEAL, dx=-.12); dot(ax, p, 'p', NAVY)
    ax.set_xlim(-1.15, 1.45); ax.set_ylim(-1.15, 1.15)
    ax = axs[1]; frame(ax, 'Directrices tangent to one parabola')
    P(ax, circ, color=NAVY, lw=.8, ls='--')
    fr, gr = f/p, g/p; delta = (1-fr)*(1-gr); zeta = delta + 2*(1-fr*gr); e = delta/abs(delta); k = abs(delta)/8
    uv = zeta/delta; u, v = uv.real, uv.imag; X0, Y0, L = -k*(1+v*v), 2*k*u*v, k*u*u
    h = np.linspace(-12, 12, 2001); env = p*(e*(X0 + L*h*h + 1j*(Y0 - 2*L*h)) - 1)
    for lam in np.exp(2j*np.pi*np.arange(48)/48 + .05j):
        V = triangle(lam, f, g)
        if min(abs(V-p)) < 1e-2: continue
        Cm = isogonal_circumconic(p, p+1j*p, V); F, _ = parabola_focus(Cm); dl = polar(Cm, F)
        n = complex(dl[0], dl[1]); z0 = -dl[2]*n
        P(ax, [z0 - 6j*n, z0 + 6j*n], color=GRAY, lw=.5, zorder=1)
    P(ax, env, color=RED, lw=1.5)
    win = (-1.7, 1.35, -1.25, 1.7)
    inside = [hh for hh in h if win[0] < (p*(e*(X0 + L*hh*hh + 1j*(Y0 - 2*L*hh)) - 1)).real < -0.2 and 0.2 < (p*(e*(X0 + L*hh*hh + 1j*(Y0 - 2*L*hh)) - 1)).imag < win[3]-0.3]
    hD = inside[len(inside)//2]; D = p*(e*(X0 + L*hD*hD + 1j*(Y0 - 2*L*hD)) - 1)
    tdir = p*e*(2*L*hD - 2j*L); tdir = tdir/abs(tdir)
    P(ax, [D - 3*tdir, D + 3*tdir], color=TEAL, lw=1.3)
    Fs = M + (f-g)**2*p/(2*(p-f)*(p-g))
    dot(ax, D, 'D', TEAL, dx=-.16, dy=.04); dot(ax, Fs, 'F*', RED, dx=-.12); dot(ax, p, 'p', NAVY)
    ax.set_xlim(win[0], win[1]); ax.set_ylim(win[2], win[3])
    fig.tight_layout(); fig.savefig(path, dpi=200 if path.endswith('png') else None, bbox_inches='tight'); plt.close(fig)

def persp_points(V, p):
    Cm = isogonal_circumconic(p, p+1j*p, V); return perspector(V, Cm)[0]
def fig2(path):
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7))
    lamg = np.exp(2j*np.pi*(np.arange(240)+.5)/240)
    for ax, (name, fam) in zip(axs, [('Bicentric', ('bi', .55)), ('MacBeath', ('mac', .55)), ('Brocard', ('bro', .45))]):
        frame(ax, name); P(ax, circ, color=NAVY, lw=.8)
        cens = []
        for pp in np.exp(2j*np.pi*np.arange(12)/12 + .13j):
            pts = []
            for lam in lamg:
                if fam[0] == 'bro':
                    t = fam[1]; rj = lam**(1/3)*np.exp(2j*np.pi*np.arange(3)/3); V = (rj + t)/(1 + np.conj(t)*rj)
                else:
                    r = fam[1]; V = triangle(lam, r, r if fam[0] == 'bi' else 0)
                if min(abs(V-pp)) < 2e-2: continue
                pts.append(persp_points(V, pp))
            pts = np.array(pts); ok = abs(pts) < 6
            P(ax, np.r_[pts[ok], pts[ok][:1]], color=GRAY, lw=.7)
            cens.append(center_of_conic(conic_through(pts[ok][::max(1, ok.sum()//7)][:5])))
        # full centre path
        path_c = []
        for pp in np.exp(1j*th[::6]):
            pts = []
            for lam in np.exp(2j*np.pi*(np.arange(7)+.37)/7):
                if fam[0] == 'bro':
                    t = fam[1]; rj = lam**(1/3)*np.exp(2j*np.pi*np.arange(3)/3); V = (rj + t)/(1 + np.conj(t)*rj)
                else:
                    r = fam[1]; V = triangle(lam, r, r if fam[0] == 'bi' else 0)
                pts.append(persp_points(V, pp))
            path_c.append(center_of_conic(conic_through(pts[:5])))
        P(ax, np.array(path_c), color=RED, lw=1.3)
        cens = np.array(cens); ax.plot(cens.real, cens.imag, 'o', color=TEAL, ms=3)
        ax.set_xlim(-1.08, 1.08); ax.set_ylim(-1.08, 1.08)
    fig.tight_layout(); fig.savefig(path, dpi=200 if path.endswith('png') else None, bbox_inches='tight'); plt.close(fig)

def fig0(path):
    """Plain-language picture for the README: the triangle family itself."""
    fig, ax = plt.subplots(figsize=(3.6, 3.6)); frame(ax, 'One circle, one ellipse, endless triangles')
    P(ax, circ, color=NAVY, lw=1.3); P(ax, caustic(f, g), color=TEAL, lw=1.6)
    cols = ['#2E5E8C', '#C0392B', '#7A9A3A', '#B07A1E']
    for k, lam in enumerate(np.exp(1j*np.array([.3, 1.9, 3.4, 5.0]))):
        V = triangle(lam, f, g); P(ax, np.r_[V, V[0]], color=cols[k], lw=1.1)
        ax.plot(V.real, V.imag, 'o', color=cols[k], ms=3)
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1)
    fig.tight_layout(); fig.savefig(path, dpi=200 if path.endswith('png') else None, bbox_inches='tight'); plt.close(fig)

if __name__ == '__main__':
    out = os.path.dirname(os.path.abspath(__file__))
    for ext in ('pdf', 'png'):
        fig0(os.path.join(out, f'fig0_triangle_family.{ext}')); fig1(os.path.join(out, f'fig1_simson_directrix.{ext}')); fig2(os.path.join(out, f'fig2_perspector_centres.{ext}'))
    print('figures written')
