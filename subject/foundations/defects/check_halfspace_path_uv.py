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
    power = 1.0 if hol else 0.5
    return V,curr,np.exp(phi)/(np.linalg.det(Lbb)*math.prod(t))**power


def compute_literal(eps, up, a, b, A, Bfix, lam, eta, nquad, word=(0,0,0)):
    nodes, weights = leggauss(nquad)
    nodes = eps+(1+nodes)*(up-eps)/2
    weights *= (up-eps)/2
    inc = np.array([[1.,-1.,0.,0.],[0.,1.,-1.,0.],[0.,0.,1.,-1.]])
    lam = np.asarray(lam)
    def cof(V,J,e):
        z = np.zeros(3); z[e]=-J[e]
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
                vr,jr,zr=face_gaussian(siginc,t,np.array([A,Bfix]),np.zeros(2),False)
                cr=[cof(vr,jr,e) for e in inds]
                total += (-1)**(q+1)*(ch[0]*cr[1]-ch[1]*cr[0])*zh*zr*currents*(
                    eta**pat.count(-1))*weights[i]*weights[j]/4
    return total


def weighted_uv(a,b,A,B,lam,eta,L,word):
    H=a-b
    h0=sum(lam)*a
    def channel(R):
        if R == 0: return mp.mpf(0)
        rho=H*H+R*R
        ans=0
        for begin,end in [((0,0),(1,1)),((1,1),(0,1)),((0,1),(0,0))]:
            dp=[e-f for e,f in zip(end,begin)]
            ell=sum(x*y for x,y in zip(lam,dp))
            def integrand(u):
                p=[x+u*y for x,y in zip(begin,dp)]
                q=[p[0],p[1]-p[0],1-p[1]]
                m=max(q)
                x=rho*m/L if L != mp.inf else 0
                coeff=[mp.mpf(1)]
                for e,c in enumerate(word):
                    shift=sum(lam[i]*(p[i]-int(e<=i)) for i in range(2))
                    for _ in range(c):
                        next=[mp.mpf(0)]*(len(coeff)+1)
                        for j,v in enumerate(coeff):
                            next[j]+=shift*v
                            next[j+1]+=H*v
                        coeff=next
                return -R*ell*mp.exp(h0-H*sum(lam[i]*p[i] for i in range(2)))*sum(
                    c*mp.gammainc(j+mp.mpf("0.5"),x,mp.inf)
                    /rho**(j+mp.mpf("0.5")) for j,c in enumerate(coeff))
            ans+=mp.quad(integrand,[0,mp.mpf("0.5"),1])
        return ans
    return channel(A-B)+eta*channel(A+B)


def finite_upper(eps, L, a, b, A, B, lam, eta, nquad):
    """Stokes upper-face integral, split into ordered angular chambers."""
    a,b,A,B,eps,L = map(float,(a,b,A,B,eps,L))
    lam=np.asarray(lam,dtype=float)
    c=a*sum(lam); delt=a-b
    nodes,weights=leggauss(nquad)
    nodes=(nodes+1)/2; weights/=2
    alpha=eps/L
    taut=[k*(1-alpha)/(k*(1-alpha)+3*alpha) for k in (1,2)]
    u=np.ones(3)/3
    total=0.
    for perm in itertools.permutations(range(3)):
        j=perm[-1]
        grad=[int(i==j)-int(i+1==j) for i in range(2)]
        det=grad[0]*lam[1]-grad[1]*lam[0]
        ds=[]
        for k,tau in enumerate(taut,1):
            v=np.zeros(3); v[list(perm[-k:])]=1/k
            ds.append(tau*(v-u))
        jac=abs(np.linalg.det(np.cumsum(np.stack(ds),axis=1)[:,:2]))
        for v,w in itertools.product(range(nquad),repeat=2):
            x=nodes[v]; y=nodes[w]
            q=u+x*ds[0]+(1-x)*y*ds[1]
            p=np.cumsum(q)[:2]
            m=q[j]
            heat= sum(sign*R*math.exp(-(delt*delt+R*R)*m/L)
                      for sign,R in ((1,A-B),(eta,A+B)))
            total+=jac*(1-x)*weights[v]*weights[w]*det*heat*math.exp(c-delt*(lam@p))/math.sqrt(L*m)
    return total


def main():
    mp.mp.dps=45
    a,b,A,B=map(mp.mpf,("1","0","0.9","0.2"))
    lam=tuple(map(mp.mpf,("1","2")))
    L=mp.mpf("1.6")
    for eta in (-1,1):
        num = compute_literal(0.22, float(L), float(a), float(b), float(A), float(B),
                              tuple(map(float,lam)),eta,28)
        upper = finite_upper(0.22,L,a,b,A,B,lam,eta,22)
        print(eta,"finite box",num,"upper",upper,"error",abs(num-upper))
        assert abs(num-upper)<1e-12
    for eta,word in ((1,(0,0,0)),(-1,(0,0,0)),(1,(1,0,0)),(-1,(0,2,0))):
        target=float(weighted_uv(a,b,A,B,lam,eta,L,word))
        seq=[compute_literal(ep,float(L),float(a),float(b),float(A),float(B),
                             tuple(map(float,lam)),eta,36,word) for ep in (2e-3,2e-4,2e-5)]
        errors=[abs(x-target) for x in seq]
        print(eta,word,"UV",target,"errors",errors)
        assert errors[-1]<4e-4 and errors[-1]<errors[1]<errors[0]
    for eta in (-1,1):
        zero=weighted_uv(a,b,A,B,lam,eta,mp.inf,(0,0,0))
        weighted=weighted_uv(a,b,A,B,lam,eta,mp.inf,(1,0,0))
        print(eta,"cutoff removed unweighted",mp.nstr(zero,4),"one current",mp.nstr(weighted,30))
        assert abs(zero)<mp.mpf("1e-40") and abs(weighted)<mp.mpf("1e-40")


if __name__ == "__main__":
    main()
