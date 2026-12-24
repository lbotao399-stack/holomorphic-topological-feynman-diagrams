"""Independent checks of the signed path switching and UV integration."""
import itertools
import math
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def face_gaussian(B, t, fixed, source, hol):
    """Gaussian precision and exterior cofactor from signed incidence."""
    V, F = B[:,1:-1], B[:,[0,-1]]
    Lbb = V.T @ (V/t[:,None]); Lbf = V.T @ (F/t[:,None])
    Lff = F.T @ (F/t[:,None]); interp = -np.linalg.solve(Lbb,Lbf)
    schur = Lff+Lbf.T@interp
    curr = (V@(interp@np.conj(fixed)+np.linalg.solve(Lbb,source))
            +F@np.conj(fixed))/t
    phi = source @ (interp @ fixed) - np.conj(fixed) @ schur @ fixed
    if not hol:
        phi += source @ (interp @ fixed) + source @ np.linalg.solve(Lbb,source)
    power = 1.0 if hol else 0.5
    return V,curr,np.exp(phi)/(np.linalg.det(Lbb)*math.prod(t))**power


def compute_literal(eps, up, a, b, A, Bfix, lam, eta, nquad, word=(0,0,0), kappa=(0,0)):
    nodes, weights = leggauss(nquad)
    nodes = eps+(1+nodes)*(up-eps)/2
    weights *= (up-eps)/2
    inc = np.array([[1.,-1.,0.,0.],[0.,1.,-1.,0.],[0.,0.,1.,-1.]])
    lam = np.asarray(lam)
    def cof(V,J,e):
        z = np.zeros(3,dtype=complex); z[e]=-J[e]
        return np.linalg.det(np.column_stack([V,z]))
    total=0.
    for q in range(3):
        inds=[e for e in range(3) if e!=q]
        for i,j in itertools.product(range(nquad),repeat=2):
            t=np.full(3,eps);t[inds]=nodes[[i,j]]
            vh,jh,zh=face_gaussian(inc,t,np.array([a,b]),lam,True)
            currents = math.prod(jh[e]**word[e] for e in range(3))
            ch=[cof(vh,jh,e) for e in inds]
            for pat in itertools.product((1,-1),repeat=3):
                siginc=inc.copy()
                for e,h in enumerate(pat):
                    siginc[e,e+1]=-h
                vr,jr,zr=face_gaussian(siginc,t,np.array([A,Bfix]),1j*np.asarray(kappa),False)
                cr=[cof(vr,jr,e) for e in inds]
                total += (-1)**(q+1)*(ch[0]*cr[1]-ch[1]*cr[0])*zh*zr*currents*(
                    eta**pat.count(-1))*weights[i]*weights[j]/4
    return total


def radial0(rho,F,up):
    b=mp.sqrt(rho*F)
    if up==mp.inf:
        return mp.sqrt(mp.pi/rho)*mp.exp(-2*b)
    x=mp.sqrt(rho/up); y=mp.sqrt(F*up)
    return mp.sqrt(mp.pi/rho)*(mp.exp(-2*b)*mp.erfc(x-y)+mp.exp(2*b)*mp.erfc(x+y))/2


def fourier_uv(a,b,A,B,lam,kappa,eta,L,word):
    H=a-b; h0=sum(lam)*a
    ans=0
    for pat in itertools.product((1,-1),repeat=3):
        R=A-B*math.prod(pat); rho=H*H+R*R
        k=[pat[0]*kappa[0],pat[0]*pat[1]*kappa[1]]
        for begin,end in [((0,0),(1,1)),((1,1),(0,1)),((0,1),(0,0))]:
            dp=[e-f for e,f in zip(end,begin)]
            ell=sum(x*y for x,y in zip(lam,dp))
            kk=sum(x*y for x,y in zip(k,dp))
            def integrand(u):
                p=[x+u*y for x,y in zip(begin,dp)]
                q=[p[0],p[1]-p[0],1-p[1]]
                M=max(q)
                F=sum(k[i]*k[j]*(min(p[i],p[j])-p[i]*p[j])
                      for i in range(2) for j in range(2))
                F=max(mp.mpf(0),F)
                coeff=[mp.mpf(1)]
                for e,c in enumerate(word):
                    shift=sum(lam[i]*(p[i]-int(e<=i)) for i in range(2))
                    for _ in range(c):
                        nxt=[mp.mpf(0)]*(len(coeff)+1)
                        for j,v in enumerate(coeff):
                            nxt[j]+=shift*v;nxt[j+1]+=H*v
                        coeff=nxt
                up=L/M
                moment=sum(c*(-1)**j*mp.diff(lambda r: radial0(r,F,up),rho,j)
                           for j,c in enumerate(coeff))
                phase=h0-H*sum(lam[i]*p[i] for i in range(2))+2j*sum(
                    k[i]*(A-R*p[i]) for i in range(2))
                return -(R*ell-1j*H*kk)*mp.exp(phase)*moment
            ans+=eta**pat.count(-1)*mp.quad(integrand,[0,mp.mpf("0.5"),1])/4
    return ans


def check_moments():
    lim=["1.7","2.1","0.8"]
    for rho,F,up in [tuple(map(mp.mpf,lim)),(mp.mpf("0.9"),mp.mpf(0),mp.inf)]:
        for j in range(4):
            expected=mp.quad(lambda s:mp.exp(-rho/s-F*s)*s**(-j-mp.mpf("1.5")),
                             [0,up]) if up!=mp.inf else mp.quad(
                                 lambda u:2*mp.exp(-u*u)*(u*u/rho)**j/mp.sqrt(rho),[0,mp.inf])
            actual=(-1)**j*mp.diff(lambda r:radial0(r,F,up),rho,j)
            assert abs(expected-actual)<mp.mpf("1e-32")
    print("8 independent scale-integral comparisons passed.")


def main():
    mp.mp.dps=36
    a,b,A,B=map(mp.mpf,("1","0","0.9","0.2")); L=mp.mpf("1.6")
    lam=tuple(map(mp.mpf,("1","2"))); kk=tuple(map(mp.mpf,("1.2","0.4")))
    check_moments()
    for eta,word in ((1,(0,0,0)),(-1,(1,0,0))):
        target=complex(fourier_uv(a,b,A,B,lam,kk,eta,L,word))
        seq=[compute_literal(ep,float(L),float(a),float(b),float(A),float(B),
                             tuple(map(float,lam)),eta,30,word,tuple(map(float,kk)))
             for ep in (2e-3,2e-5,2e-7)]
        errors=[abs(x-target) for x in seq]
        print(eta,word,"UV",target,"errors",errors)
        assert errors[-1]<2e-4 and errors[-1]<errors[1]<errors[0]
        full=fourier_uv(a,b,A,B,lam,kk,eta,mp.inf,word)
        print(eta,"cutoff removed",mp.nstr(full,30))
        assert abs(mp.im(full))<mp.mpf("1e-30") and abs(full)>mp.mpf("1e-4")


if __name__ == "__main__":
    main()
