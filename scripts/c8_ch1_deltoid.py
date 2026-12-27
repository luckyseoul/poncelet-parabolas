"""Challenge 1, Simson-line half (Theorem 7, v2): over the homothetic family with fixed Brianchon point Ap, the vertex
tangents (Simson lines) of the inparabolas envelop a Steiner deltoid.
Claims checked:
 (i)  H(m) = m.Ap - 1/2 (m.d0)(m^T A A^T m) is the support function of the vertex tangent with normal m (geometric construction);
 (ii) H(m) = m.z0 + R cos(3 theta - arg d0), z0 = Ap - (a^2+b^2)/4 d0 - (a^2-b^2)/8 conj(d0), R = -(a^2-b^2)|d0|/8  (exact, sympy);
 (iii) envelope = deltoid: cusps z0 + 3 rho u, u^3 = d0/|d0|, rho=(a^2-b^2)|d0|/8; incircle radius |rho| (rho signed); degree 4, class 3;
 (iv) z0 traces the ellipse x = (5a^2-b^2)/(8a) cos phi, y = (5b^2-a^2)/(8b) sin phi.
"""
import numpy as np, sympy as sp, sys
sys.path.insert(0,'.')
from common import bary, min_implicit_degree
rng=np.random.default_rng(11)
def dot(u,v): return (np.conj(u)*v).real
def Amul(a,b,z): return a*z.real+1j*b*z.imag
err=dict(support=0,decomp=0,cusp=0,incircle=0,centre_ellipse=0)
for a,b in [(1.0,0.6),(1.4,0.5),(0.7,1.1),(2.0,0.4)]:
    for phi in rng.random(3)*2*np.pi:
        p=np.exp(1j*phi); Ap=Amul(a,b,p); d0=p.real/a+1j*p.imag/b
        z0=Ap-(a*a+b*b)/4*d0-(a*a-b*b)/8*np.conj(d0); rho=(a*a-b*b)*abs(d0)/8; psi=np.angle(d0)
        # (iv)
        err['centre_ellipse']=max(err['centre_ellipse'],abs(z0-((5*a*a-b*b)/(8*a)*np.cos(phi)+1j*(5*b*b-a*a)/(8*b)*np.sin(phi))))
        # (i) geometric: triangles = A(rotating equilateral), inparabola with perspector Ap
        for t in rng.random(8)*2*np.pi:
            V=Amul(a,b,np.exp(1j*(t+2*np.pi*np.arange(3)/3)))
            u,v,w=bary(Ap,V)
            Qb=np.array([[0,1/w,1/v],[1/w,0,1/u],[1/v,1/u,0]])/2   # dual inconic with perspector (u:v:w)
            T=np.array([[V[0].real,V[1].real,V[2].real],[V[0].imag,V[1].imag,V[2].imag],[1,1,1]])
            D=T@Qb@T.T          # Cartesian dual conic: line l=(l1,l2,l3) tangent iff l^T D l = 0
            ax=D@np.array([0,0,1.]); m=(ax[0]+1j*ax[1]); m/=abs(m)   # axis direction = normal of vertex tangent
            # tangent (m1,m2,-h): l^T D l linear in h (D33 = 0 for parabola)
            l0=np.array([m.real,m.imag,0.]); e3=np.array([0,0,1.])
            assert abs(e3@D@e3)<1e-9*np.abs(D).max()
            h=(l0@D@l0)/(2*(l0@D@e3))
            H=dot(m,Ap)-0.5*dot(m,d0)*dot(m,Amul(a*a,b*b,m))
            err['support']=max(err['support'],abs(h-H))
            Hd=dot(m,z0)-rho*np.cos(3*np.angle(m)-psi)
            err['decomp']=max(err['decomp'],abs(H-Hd))
        # (iii) envelope curve from support function, cusps and incircle
        th=np.linspace(0,2*np.pi,20001)[:-1]; m=np.exp(1j*th)
        H=dot(m,z0)-rho*np.cos(3*th-psi); Hp=dot(1j*m,z0)+3*rho*np.sin(3*th-psi)
        z=m*(H+1j*Hp)
        sp_=np.abs(np.gradient(z)); cus=z[np.argsort(sp_)[:200]]
        pred=z0+3*rho*np.exp(1j*(psi+2*np.pi*np.arange(3))/3)
        err['cusp']=max(err['cusp'],max(min(abs(cus-q)) for q in pred))
        err['incircle']=max(err['incircle'],abs(abs(z-z0).min()-abs(rho)))
        if (a,b)==(1.0,0.6):
            d,k,_=min_implicit_degree(z[::50],maxdeg=6,tol=1e-8)
            print(f'a={a} b={b} phi={phi:.3f}: envelope implicit degree {d}')
for k,v in err.items(): print(f'max error {k}: {v:.2e}')
# (ii) exact identity
a,b,c,s,p1,p2=sp.symbols('a b c s p1 p2',real=True)
H=a*p1*c+b*p2*s-sp.Rational(1,2)*(p1*c/a+p2*s/b)*(a**2*c**2+b**2*s**2)
z0x=a*p1-(a**2+b**2)/4*p1/a-(a**2-b**2)/8*p1/a
z0y=b*p2-(a**2+b**2)/4*p2/b+(a**2-b**2)/8*p2/b
# R cos(3th-psi)|d0| form: -(a^2-b^2)/8 * Re(conj(d0) e^{3i th}),  e^{3i th}=(c+is)^3 on c^2+s^2=1
d0=p1/a+sp.I*p2/b; e3=sp.expand((c+sp.I*s)**3)
deltoid=-(a**2-b**2)/8*sp.re(sp.expand(sp.conjugate(d0)*e3))
diff=sp.expand(H-(c*z0x+s*z0y+deltoid)*(1))  # cubic H vs: linear part needs (c^2+s^2) homogenisation
diff=sp.expand(H-((c*z0x+s*z0y)*(c**2+s**2)+deltoid) + (a*p1*c+b*p2*s)*(c**2+s**2) - (a*p1*c+b*p2*s))
# simpler: compare on the circle by substituting s^2 = 1-c^2 after homogenising everything to degree 3
Hh=(a*p1*c+b*p2*s)*(c**2+s**2)-sp.Rational(1,2)*(p1*c/a+p2*s/b)*(a**2*c**2+b**2*s**2)
rhs=(c*z0x+s*z0y)*(c**2+s**2)+deltoid
print('exact identity (homogeneous cubic) holds:', sp.simplify(sp.expand(Hh-rhs))==0)
# class 3: line coordinates (c(c^2+s^2), s(c^2+s^2), -Hh) have no common zero iff Hh(1,i) != 0
print('Hh(1,i) =', sp.factor(sp.simplify(Hh.subs({c:1,s:sp.I}))))
# (v) implicit quartic in coordinates centered at z0 and rotated so a cusp lies on the positive real axis
mx=0
for a,b,phi in [(1.0,0.6,0.4),(1.7,0.9,2.5),(1.2,0.3,4.0)]:
    p=np.exp(1j*phi); Ap=Amul(a,b,p); d0=p.real/a+1j*p.imag/b
    z0=Ap-(a*a+b*b)/4*d0-(a*a-b*b)/8*np.conj(d0); rho=(a*a-b*b)*abs(d0)/8; psi=np.angle(d0)
    th=np.linspace(0,2*np.pi,2001); m=np.exp(1j*th)
    H=dot(m,z0)-rho*np.cos(3*th-psi); Hp=dot(1j*m,z0)+3*rho*np.sin(3*th-psi); z=m*(H+1j*Hp)
    w=(z-z0)*np.exp(-1j*psi/3); x,y=w.real,w.imag; r2=x*x+y*y
    F=r2**2+18*rho**2*r2-8*rho*(x**3-3*x*y*y)-27*rho**4
    mx=max(mx,abs(F).max()/rho**4)
print(f'max relative residual of implicit quartic: {mx:.2e}')
