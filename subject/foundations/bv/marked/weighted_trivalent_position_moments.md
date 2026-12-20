# Weighted trivalent position-space move

Let f(y)=∏₁³|y−aᵢ|⁻¹ in R³. Write e=(1,i,0), zᵢ=e·aᵢ, Q=∑zᵢ, rᵢⱼ=|aᵢ−aⱼ| and L=∑ᵢ<ⱼrᵢⱼ. Let Iₙ be the finite part, in centered radius-R balls at infinity, of ∫(e·y)ⁿ f(y)dy. All following formulas are modulo endpoint polynomials of degree ≤n, which are killed by one derivative at each endpoint:
- I₀=−4π log L (the usual three-center perimeter potential).
- I₁=−(4π/3)(Q log L+M₁).
- I₂=−(4π/15)[(Q²+2∑zᵢ²)log L+2QM₁+M₂−M₁²].
Here M₁=∑ᵢ<ⱼ(zᵢ+zⱼ)rᵢⱼ/L and M₂=∑ᵢ<ⱼ[2(zᵢ²+zⱼ²)+(zᵢ+zⱼ)²]rᵢⱼ/L.

## Proof
Set K_b(y)=2(b·y)y−|y|²b and let K_ext act with the same vector field on the three endpoints. Direct differentiation gives (K_y+K_ext)f=−(3b·y+b·∑aᵢ)f and div K_y=6b·y; K_e(e·y)ⁿ=2n(e·y)ⁿ⁺¹. Integration by parts gives (2n+3)Iₙ₊₁=K_ext Iₙ+QIₙ+Bₙ, where Bₙ is the finite sphere flux. For R large, r³ f(rω)=1+r⁻¹ω·∑aᵢ+r⁻²F₂(ω)+O(r⁻³), with F₂=½∑ᵢ[3(ω·aᵢ)²−|aᵢ|²]+∑ᵢ<ⱼ(ω·aᵢ)(ω·aⱼ). At radius R the flux integrand is Rⁿ⁺¹(e·ω)ⁿ⁺¹ times the bracket; all lower angular orders vanish since the null monomial is harmonic. Thus B₀=4πQ/3 and B₁=(4π/15)(Q²+2∑zᵢ²), since ∫(e·ω)²(ω·a)(ω·b)dω=(8π/15)(e·a)(e·b). Finally K_ext rᵢⱼ=(zᵢ+zⱼ)rᵢⱼ, K_ext zᵢ=2zᵢ², so K_ext log L=M₁ and K_ext M₁=M₂−M₁². These prove the asserted expressions from the perimeter potential.

For n≤2 the only radial divergence is logarithmic: lower terms in the full far-field expansion are orthogonal to the harmonic (e·ω)ⁿ, and the angular log coefficient is an endpoint polynomial homogeneous of degree n. Thus radius rescaling, or smooth radial profile changes with fixed scaled profile, shift the finite part only by a constant times that polynomial. Triple endpoint derivatives annihilate the shift. At distinct endpoints, one derivative on each Coulomb factor produces at worst |y−aᵢ|⁻² locally, and decay O(|y|ⁿ⁻⁶) at infinity. The cutoff removal and differentiations commute uniformly on compact sets of separated endpoints (one can split into moving, disjoint local neighborhoods, or differentiate distributionally and then use those uniform bounds). This justifies using these differentiated formulas for a tested trivalent star: three first endpoint derivatives from the three propagators, taken before any restriction on the center coordinates. No full prism period evaluation is claimed here.

## Independent weighted Schwinger replay
```python
import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as q
from itertools import permutations
u=q.symbols("u0:3")
transverse=q.Matrix([[0,0],[1,0],[q.Rational(3,10),q.Rational(4,5)]])
z=u
R=[q.sqrt(sum((transverse[i,k]-transverse[j,k])**2 for k in range(2))+(z[i]-z[j])**2) for i,j in [(0,1),(0,2),(1,2)]]
test=tuple(map(q.Integer,(0,1,2)))
pred=(-4*q.pi*q.diff(q.log(sum(R)),*u)).subs(dict(zip(u,test))).evalf(45)
x0=np.array(transverse,dtype=float); y0=np.array(test,dtype=float)
D=(np.sum((x0[:,None,:]-x0[None,:,:])**2,axis=2)+(y0[:,None]-y0[None,:])**2)
def sch(n,k):
    x,w=leggauss(n);x=(1+x)/2;w=w/2
    rho=x[:,None]; z=x[None,:]
    p=np.broadcast_arrays(np.ones_like(rho),rho,rho*z*z)
    total=1+rho+rho*z*z
    ans=0.
    for order in permutations(range(3)):
        a=np.stack([p[j]/total for j in order],axis=-1)
        U=.5*np.einsum("...i,ij,...j->...",a,D,a)
        mu=np.sum(a*y0,axis=-1)
        d=mu[...,None]-y0
        factor=8*np.sqrt(np.prod(a,axis=-1))*(2*np.prod(d,axis=-1)/U**3+np.sum(d,axis=-1)/(2*U**2))
        mz=np.sum(a*(x0[:,0]+1j*x0[:,1]),axis=-1)
        ans+=np.sum(factor*mz**k*(2*rho*z/total**3)*w[:,None]*w[None,:])
    return ans

pair=[(0,1),(0,2),(1,2)]
Z=[transverse[j,0]+q.I*transverse[j,1] for j in range(3)]
P=sum(R); S=sum(Z)
N1=sum((Z[i]+Z[j])*r for (i,j),r in zip(pair,R))/P
N2=sum((2*(Z[i]**2+Z[j]**2)+(Z[i]+Z[j])**2)*r for (i,j),r in zip(pair,R))/P
forms=[-4*q.pi*q.log(P),-4*q.pi/3*(S*q.log(P)+N1),
       -4*q.pi/15*((S*S+2*sum(t*t for t in Z))*q.log(P)+2*S*N1+N2-N1*N1)]
for k,Q in enumerate(forms):
    g=q.diff(Q,*u).subs(dict(zip(u,test))).evalf(38)
    y=sch(112,k)
    print(k,"closed moment",g,"Schwinger",repr(y),"difference",abs(y-complex(g)))
    assert abs(y-complex(g))<2e-12

```

Receipt:
```
"0 closed moment 0.022210155475332755084567065614944458254 Schwinger np.complex128(0.022210155475332748+0j) difference 6.938893903907228e-18\n1 closed moment -0.005088883100823687154856660455762247266 - 0.039964864738945224995713440642175065631*I Schwinger np.complex128(-0.005088883100823796-0.039964864738945144j) difference 1.3739404179415138e-16\n2 closed moment 0.017032587071236868921384081976269752567 - 0.040804974289123237021816874847841899241*I Schwinger np.complex128(0.01703258707123659-0.04080497428912326j) difference 2.7833528704240246e-16\n"
```
