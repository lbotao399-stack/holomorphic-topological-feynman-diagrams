"""Independent positive quadrature of the high-weight five-star example.
Uses normalized simplex triangles, not the simple-pole reduction.
"""
import numpy as np
from scipy.special import roots_legendre, zeta
from math import pi

def grid(knots, n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(1+x)*(b-a)/2 for a,b in zip(knots,knots[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(knots,knots[1:])]))

def evaluate(n,L):
    l,wl=grid([-L,-6,-3,-1,-.3,-.08,0,.08,.3,1,3,6,L],n)
    v,wv=grid([0,.01,.06,.25,.8,1.6,pi],n)
    tt,wt=grid([0,.03,.1,.22,.38,.50,.62,.78,.9,.97,1],n+12)
    t=np.sin(pi*tt/2)**2
    wt*=pi*np.sin(pi*tt)/2
    A=np.exp(2*l)
    B=(np.exp(l[:,None])-1)**2+4*np.exp(l[:,None])*np.sin(v/2)**2
    c=t[None,None,:]*(1-t[None,None,:])
    H=np.zeros_like(B)
    for j in range(0,len(l),48):
        i=min(j+48,len(l))
        a=A[j:i,None,None]*t[None,None,:]+B[j:i,:,None]*(1-t[None,None,:])
        h=(a-c)/c
        small=np.abs(h)<3e-3
        D=np.empty_like(h)
        x=h[small]
        D[small]=1/3-x/4+x*x/5-x**3/6+x**4/7-x**5/8
        x=h[~small]
        D[~small]=(.5*x*x-x+np.log1p(x))/x**3
        H[j:i]=.5*np.sum(D*(wt[None,None,:]/c),axis=2)
    return 256/(45*pi)*np.sum(wl[:,None]*wv[None,:]*A[:,None]**3*np.sin(v[None,:])**6*H**5/B)

def reference():
    n=np.arange(1,1000001,dtype=float)
    h3=np.concatenate(([0.],np.cumsum(n[:-1]**(-3))))
    h33=np.concatenate(([0.],np.cumsum(n[:-1]**(-3)*h3[:-1])))
    z53=np.sum(n**(-5)*h3)
    z533=np.sum(n**(-5)*h33)
    z2,z3,z5,z7,z9,z11=[zeta(q) for q in (2,3,5,7,9,11)]
    terms=[-195131641/588453465600,172511*z11/360,4763230153618*z2**4/144847828125,
      128*z2**3*z5/35,-192*z2**2*z7/25,-288*z2*z9,343001988409*z3/1716322608000,
      24149*z3*z3/7290,20*z3**3/3,-737552352389*z3*z5/3972969000,-3349*z3*z7/20,
      -123523493033*z5/95351256000,3349*z5*z5/18,-82124657821*z53/827701875,
      -32*z533/5,-221719*z7/51840,-22689293*z9/1587600]
    return sum(terms)

if __name__=="__main__":
    exact=reference()
    print("evaluated exact combination",exact,flush=True)
    for n,L in ((18,16),(26,20),(36,24),(52,28)):
        val=evaluate(n,L)
        print(n,L,val,val-exact,flush=True)
