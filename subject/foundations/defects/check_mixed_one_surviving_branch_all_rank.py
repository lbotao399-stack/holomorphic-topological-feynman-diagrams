"""One-surviving-branch source: parity, split averaging, and rank-three mixed Ward."""
from itertools import combinations,product
import sympy as S

# Physical orientation flags: central + means u->root; others + along root->u.
base=[(1,0),(0,2),(2,1),(0,3),(3,1),(0,4),(4,1)]
num=0
for dirs in product((-1,1),repeat=7):
    edges=[e if d==1 else e[::-1] for e,d in zip(base,dirs)]
    for bc in product((-1,1),repeat=7):
        can=[a*b for a,b in zip(dirs,bc)]
        parity=[]
        for i in range(1,5):
            cnt=sum(a==i for a,b in edges)
            p=-(-1)**cnt
            for eta,(a,b) in zip(bc,edges):
                if i in (a,b): p*=eta
            parity.append(p)
        assert parity==[can[0]*can[2]*can[4]*can[6],can[1]*can[2],can[3]*can[4],can[5]*can[6]]
        num+=1
print(num,"exact physical-orientation and BC parity combinations.")

b=S.Rational(2,3); a=S.Rational(3,5); d=S.Rational(4,7)
Y=S.Rational(7,8); Z=S.Rational(9,10)
s,t=S.symbols("s t")
l0,l1,l2,l3=-1,2,3,4
M=S.diag(a+d,Y,Z)+b*S.ones(3)
ell=M.inv()*S.Matrix([l1*a-l0*b,l2*Y*s-l0*b,l3*Z*t-l0*b])
ha=l1-ell[0]; hd=-ell[0]; hb=-l0-sum(ell)
h=[ha,hd,hb]
assert S.expand(a*ha+d*hd+b*hb)==0
for ht in h:
    assert S.integrate(ht,(s,0,1),(t,0,1))==ht.subs({s:S.Rational(1,2),t:S.Rational(1,2)})
# This is an upper-path-2 minor after prescribing its first edge time,
# keeping branch-3 split t variable: row1 coefficient da and row2 coefficient dY.
upper_minor=S.expand(ha*(-ell[1]))
bounddelta=S.integrate(upper_minor,(t,0,1))-upper_minor.subs(t,S.Rational(1,2))
assert S.simplify(bounddelta)!=0
print("Exact bulk midpoint and Euler checks; upper-minor midpoint error =",bounddelta)

N=5
A0=S.Rational(2,3)
mom=S.Matrix([S.Rational(3,5),S.Rational(4,7)])
for sig in product((-1,1),repeat=3):
    G=S.Matrix([[-1,0],[0,-1],[-sig[0],1],[-sig[1],0],[-sig[2],0]])
    h=A0*S.Matrix([1,1,0,1,1])
    for time in ((2,3,5,7,11),(S.Rational(1,3),S.Rational(3,5),S.Rational(4,7),S.Rational(5,8),S.Rational(3,4))):
        W=S.diag(*[1/S.sympify(x) for x in time])
        Ai=(G.T*W*G).inv()
        mu=Ai*(-G.T*W*h+S.I*mom/2)
        J=W*(h+G*mu)
        V=W*G*Ai*G.T*W/2
        E=S.eye(N)
        def wick(xs):
            if not xs: return S.S.One
            i=xs[0]
            return J[i]*wick(xs[1:])+sum(V[i,j]*wick([x for x in xs[1:] if x!=j]) for j in xs[1:])
        def derivative(ids,k):
            i,j,l=ids
            dJ=lambda i:2*V[i,k]*J[k]-(J[k]/time[k] if i==k else 0)
            dV=lambda i,j:2*V[i,k]*V[k,j]-(V[k,j]/time[k] if i==k else 0)-(V[i,k]/time[k] if j==k else 0)
            d=dJ(i)*J[j]*J[l]+J[i]*dJ(j)*J[l]+J[i]*J[j]*dJ(l)
            for a,b,c in ((i,j,l),(i,l,j),(j,l,i)):
                d+=dV(a,b)*J[c]+V[a,b]*dJ(c)
            d+=(J[k]**2-S.S.One/(2*time[k])+V[k,k])*wick(list(ids))
            return G.row_join(E[:,list(ids)]).det()*d
        for I in combinations(range(N),4):
            lhs=sum((-1)**j*derivative(I[:j]+I[j+1:],k) for j,k in enumerate(I))
            rhs=sum((-1)**j*S.I*mom[j]*G[:,[1-j]].row_join(E[:,list(I)]).det() for j in range(2))
            rhs*=-wick(list(I))/2
            assert S.simplify(lhs-rhs)==0
print("80 exact dense rank-three k'=1 mixed-image Ward components.")
