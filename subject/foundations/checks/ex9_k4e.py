"""Exercise ex:K4e11, independent of htk: Omega_{K4-e} at (H,T)=(1,1) from Definitions 2.1-2.4 (s02), general sources,
and K at lambda=(0,0,1) by series substitution + 2d quadrature.  Run from the repo root."""
import sympy as sp, itertools, mpmath as mp
t=sp.symbols('t0:5', positive=True)
E=[(0,1),(0,2),(2,1),(0,3),(3,1)]; root=3; V=[0,1,2]
B=sp.zeros(5,3)
for e,(a,b) in enumerate(E):
    if a!=root: B[e,V.index(a)]+=1
    if b!=root: B[e,V.index(b)]-=1
tinv=sp.diag(*[1/x for x in t]); Td=sp.diag(*t)
l0,l1,l2=sp.symbols('l0 l1 l2'); lam=sp.Matrix([l0,l1,l2])
Lam=B.T*tinv*B
y=sp.simplify(tinv*B*Lam.inv()*lam)
# cycle basis: kernel of B^T, orient det(B^T;C)>0
ns=(B.T).nullspace(); C=sp.Matrix.hstack(*ns).T
C=C.applyfunc(lambda x: sp.nsimplify(x))
den=sp.ilcm(*[sp.fraction(x)[1] for x in C]); C=C*den
if sp.Matrix.vstack(B.T,C).det()<0: C[0,:]=-C[0,:]
print('C=',C.tolist(),'det',sp.Matrix.vstack(B.T,C).det())
M=C*Td*C.T; U=sp.factor(M.det()); print('U=',U)
# forms: dict frozen tuple(sorted idx) -> coeff
def wedge(a,b):
    out={}
    for ka,va in a.items():
        for kb,vb in b.items():
            if set(ka)&set(kb): continue
            idx=list(ka)+list(kb)
            # sign of sorting permutation
            sgn=1; arr=idx[:]
            for i in range(len(arr)):
                for j in range(len(arr)-1-i):
                    if arr[j]>arr[j+1]: arr[j],arr[j+1]=arr[j+1],arr[j]; sgn=-sgn
            k=tuple(arr); out[k]=out.get(k,0)+sgn*va*vb
    return out
def one(coeffs): return {(e,):c for e,c in enumerate(coeffs) if c!=0}
dM=[[one([sp.diff(M[i,j],x) for x in t]) for j in range(2)] for i in range(2)]
Minv=M.inv()
# A = -1/2 dM Minv ^ dM ; A_01
A01={}
for k in range(2):
    for l in range(2):
        term=wedge(dM[0][k],{k2:v*Minv[k,l] for k2,v in dM[l][1].items()})
        for kk,vv in term.items(): A01[kk]=A01.get(kk,0)+sp.Rational(-1,2)*vv
psi=[one([C[r,e]*y[e] for e in range(5)]) for r in range(2)]
Om=wedge(wedge(A01,psi[0]),psi[1])
f0=sp.together(Om.get((1,2,3,4),0))
g=sp.simplify(f0/t[0]*U**sp.Rational(-3,2))   # U^{-H} * U^{-1/2}
print('2 U^(5/2) g =', sp.factor(sp.simplify(g*2*U**sp.Rational(5,2))), '  (= -l2*l3, l3 = -(l0+l1+l2))')
g=g.subs({l0:0,l1:0,l2:1})
# series substitution t1=s x, t2=s(1-x), t3=r w, t4=r(1-w); chart r=1
s,x,w,r=sp.symbols('s x w r',positive=True)
h=g.subs({t[1]:s*x,t[2]:s*(1-x),t[3]:r*w,t[4]:r*(1-w)})*s*r   # Jacobians ds dx -> s, dr dw -> r
h=sp.simplify(sp.integrate(sp.integrate(sp.expand(sp.simplify(h*(t[0]*s+s*r+r*t[0])**sp.Rational(9,2))),(x,0,1)),(w,0,1)))
h=h/(t[0]*s+s*r+r*t[0])**sp.Rational(9,2)
print('after x,w:',sp.factor(h))
# projective (t0,s,r): chart r=1, but h must be degree -3 homogeneous in (t0,s,r): check
cst=sp.simplify(h.subs({t[0]:2*t[0],s:2*s,r:2*r})/h); print('scaling', cst)
hf=sp.lambdify((t[0],s),h.subs(r,1),'mpmath')
mp.mp.dps=20
val=mp.quad(lambda a,b: hf(a,b),[0,1,mp.inf],[0,1,mp.inf])
print('K(0,0,1) =',val,' pi/3 =',mp.pi/3)
print('PASS' if abs(val/(mp.pi/3)-1)<1e-9 else 'FAIL')
