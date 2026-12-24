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
## Cubic extension for the actual fiber-projected one-form
For any n, the scalar finite part modulo holomorphic endpoint polynomials is
  Iₙ ≡ −4π (K_ext+Q)ⁿ log L / (3·5···(2n+1)).
The denominator is one for n=0. In each far-field order k, the coefficient in f is a polynomial in the angular variables of degree at most k, so that null harmonic degree n kills all lower orders. The log coefficient at k=n is a holomorphic polynomial in the zᵢ: only the top angular part can contribute, and integrating (e·ω)ⁿ times a degree-n product of ω·aᵢ pairs each e with an endpoint vector, since e²=0. Exactly the same argument makes the finite flux Bₙ a holomorphic polynomial of degree n+1. These statements prove the recurrence modulo holomorphic polynomials, not modulo arbitrary endpoint polynomials.

In particular with S₂=∑zᵢ² and S₃=∑zᵢ³, define Jᵢⱼ=zᵢ+zⱼ and M₃=∑[Jᵢⱼ³+6Jᵢⱼ(zᵢ²+zⱼ²)+8(zᵢ³+zⱼ³)]rᵢⱼ/L. Then I₃ equals, modulo holomorphic polynomials,
  −(4π/105)[(Q³+6QS₂+8S₃)log L+3(Q²+2S₂)M₁+3Q(M₂−M₁²)+M₃−3M₁M₂+2M₁³].
In the unprojected scalar problem the cubic log ambiguity can matter: its mixed derivative ∂z₁∂z₂∂z₃ is 8π/35, since the only cross-term is the angular integral of (e·ω)³(ω·a₁)(ω·a₂)(ω·a₃). But every term in the projected star after taking both fiber anti-differentials has at least one endpoint ∂uᵢ: otherwise every one-form factor would be a du displacement and no dbar(z_y) leg would occur. This kills the holomorphic cutoff polynomials identically.

The projected star with test (e·y)³ is in fact absolutely convergent at infinity. For each pair of propagators supplying the two fiber legs, their fiber two-vectors have identical leading term up to edge reversal, so the pair's determinant vanishes to leading order and is O(|y|⁻⁵), uniformly for centers in a fixed compact set. The third one-form is O(|y|⁻²), hence the tested projected coefficient is O(|y|⁻⁴) in three real fiber dimensions. At finite separated centers the local bound is still a single |y−aᵢ|⁻² pole. Projection of the differentiated finite-part expression is therefore equal to the ordinary fiber integral for n=3. For n≥4 this bound alone does not justify absolute integration or interchange with outer graph integrations; only the specified radial finite part is asserted.

Independent numerical check for the cubic formula: extend the weighted Schwinger script above with
```python
N3=sum(((Z[i]+Z[j])**3+6*(Z[i]+Z[j])*(Z[i]**2+Z[j]**2)+8*(Z[i]**3+Z[j]**3))*r for (i,j),r in zip(pair,R))/P
s2=sum(t*t for t in Z); s3=sum(t**3 for t in Z)
forms += [-4*q.pi/105*((S**3+6*S*s2+8*s3)*q.log(P)+3*(S*S+2*s2)*N1+3*S*(N2-N1*N1)+N3-3*N1*N2+2*N1**3)]

```
The same loop then gives the cubic triple-real derivative 0.025375104244180829660704085355439812204−0.020674879451479130749720972866483442298 i, vs direct Schwinger 0.02537510424418059−0.0206748794514793 i, discrepancy 2.92×10⁻¹⁶.