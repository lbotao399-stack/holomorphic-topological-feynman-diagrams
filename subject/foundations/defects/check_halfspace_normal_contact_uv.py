"""Normal two-edge image cutoff and its diagonal derivative control."""
import itertools
import math

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def literal(A,B,kappa,eta,eps,L,nquad):
    nodes,weights=leggauss(nquad)
    nodes=eps+(1+nodes)*(L-eps)/2
    weights*=(L-eps)/2
    total=0j
    fixed=np.array([A,B])
    for missing in (0,1):
        e=1-missing
        for t,wt in zip(nodes,weights):
            T=np.full(2,eps); T[e]=t
            for u,v in itertools.product((-1,1),repeat=2):
                M=np.array([[1.,-u,0.],[0.,1.,-v]])
                b=M[:,1]; F=M[:,[0,2]]
                K=b@(b/T); Lbf=b@(F/T[:,None]); Lff=F.T@(F/T[:,None])
                center=-(Lbf@fixed)/K
                J=(b*(center+1j*kappa/K)+F@fixed)/T
                E=fixed@(Lff-np.outer(Lbf,Lbf)/K)@fixed
                phi=-E-kappa*kappa/K+2j*kappa*center
                X=np.zeros(2,dtype=complex); X[e]=-J[e]
                ext=b[0]*X[1]-b[1]*X[0]
                total+=((-1)**missing)*wt*eta**((u<0)+(v<0))*ext*np.exp(phi)/(
                    2*math.sqrt(K*math.prod(T)))
    return total


def limit(A,B,kappa,eta,L):
    def h(x):
        return math.copysign(math.erfc(abs(x)/math.sqrt(L)),x) if x else 0
    return math.sqrt(math.pi)*(h(A-B)+eta*h(A+B))*(
        math.cos(2*kappa*A)-math.cos(2*kappa*B))


def main():
    for eta,eps in itertools.product((-1,1),(0.002,0.0002,0.00002)):
        discrepancies=[]
        for A,B in ((1.,0.5),(1.,1.),(1.+math.sqrt(eps),1.),(0.8,1.1)):
            got=literal(A,B,1.7,eta,eps,1.4,190)
            want=limit(A,B,1.7,eta,1.4)
            discrepancies.append(abs(got-want))
        assert max(discrepancies)<12*math.sqrt(eps)
        print(eta,eps,"finite-box discrepancies incl diagonal and shrinking collar",
              [round(x,11) for x in discrepancies])
    mp.mp.dps=32
    k=mp.mpf("0.4")
    f=lambda x:(x-1)**2*(2-x)**2
    fp=lambda x:2*(x-1)*(2-x)*(3-2*x)
    g=lambda x:(x-1)**3*(2-x)**2
    gp=lambda x:(x-1)**2*(2-x)*(8-5*x)
    C=lambda x:mp.cos(2*k*x)
    Cp=lambda x:-2*k*mp.sin(2*k*x)
    for eta in (-1,1):
        lhs=mp.quad(lambda a: fp(a)*(
            mp.quad(lambda b:(1+eta)*(C(a)-C(b))*gp(b),[1,a])+
            mp.quad(lambda b:(-1+eta)*(C(a)-C(b))*gp(b),[a,2])),[1,2])*mp.sqrt(mp.pi)
        rhs=-2*mp.sqrt(mp.pi)*mp.quad(lambda a:Cp(a)*f(a)*g(a),[1,2])
        assert abs(lhs-rhs)<mp.mpf("1e-27")
        print(eta,"distribution against compactly supported product test", mp.nstr(lhs,25))


if __name__=="__main__":
    main()
