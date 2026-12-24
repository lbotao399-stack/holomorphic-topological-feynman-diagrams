# Exact absolutely convergent evenized sphere formula for the first prism master

Use the [direct STF chart for the second master](prism_direct_stf_q.md) and its notation A,B,D for the two cross-product quadruples and denominator (D includes |c|³), x₅=0, c=x₃−x₄ and s=x₄. Sphere S¹⁴ uses (x₀,x₁,x₂,c,s). Put d=(x₀+x₁+x₂−x₃−x₄)/3 and use the holomorphic test −d_z(z₀−z₁)(z₀−z₂)(z₁−z₂). In the canonical prism affine basis, this test pairs to J=26/45−12p−q, as checked by monomial factorials in the interlayer note. Write L=(d,x₀−x₁,x₀−x₂,x₁−x₂). Let E_b denote averaging a function under (c,s)→(−c,−s) with all three top positions fixed. Then
  J = −1/(288π⁵) ∫_{S¹⁴} E_b{ STF(L) · [STF(A)−STF(B)] / D } dσ.
This formula is **absolute after the stated evenization**. It makes π⁵J a real Kontsevich–Zagier period; it does not evaluate either master or give a ζ(2)-membership assertion. The normalization is the same as the direct q formula except that the left hand side is a pairing, not half the pairing, and the minus sign is the sign in the test definition. SO(3) STF averaging is optional for convergence, commutes with bottom inversion, and preserves all estimates.

## Proof of absolute integration and radial limit

It suffices to consider a bounded Euclidean radial shell before integrating its radial scale. Denote b=max(|x₃|,|x₄|), and let r₀≤r₁≤r₂ be the sorted three top distances to the anchored bottom vertex. Any permutation needed to sort them changes only labels in the two cyclic assignments and a harmless sign. Write the two terms of the top anti wedge as products of three local 2×2 crosses between incident top edges and the corresponding rungs. For these estimates it is harmless to drop phases.

### Region r₀≥4b
The rung denominators are comparable to rᵢ³. Relative to the crude 6-propagator product bound, both cyclic assignments have an extra factor r₀/r₂. In the cyclic assignment in which the far top vertex receives the edge from the nearest top vertex, the cross there gives r₀/r₂. In the other assignment the middle top vertex receives the edge from the nearest and the far top vertex receives the edge from the middle, giving the product (r₀/r₁)(r₁/r₂). This follows directly from (xᵢ−xⱼ)×(xᵢ−Bᵢ)=(Bᵢ−xⱼ)×(xᵢ−Bᵢ), up to orientation sign, where Bᵢ is its matched bottom site. The same relative bound holds after up to two bottom derivatives of the term, with a cost at most r₀⁻¹ for each derivative: differentiate the displayed bilinear cross and the rung denominator, with b≪r₀, while the top differences are held fixed. Bottom derivatives of d_z cost at most r₂⁻¹ relative to its O(r₂) upper bound. Top factors in the test are unchanged.

At bottom collapse the top six-form is the wedge of all edges of rooted K₄. It is identically zero since every bare edge annihilates the common weighted Euler vector. With all top positions nonzero, that vector is nonzero; continuity covers the exceptional configurations. The bottom wedge times |c|⁻³ is even under full bottom inversion. The evenized smooth factor therefore vanishes at least quadratically in bottom variables by Taylor's theorem: gain b²/r₀² in addition to r₀/r₂. The integral of the absolute bare bottom factor in a shell of size b is at most C b⁻² db, since its degree is −7 in real dimension six. The unit bottom shell is absolutely integrable: near any one of c,x₃,x₄=0 the cross gives one vanishing factor, so that unique pair singularity has degree −2 in codimension three, while no two can vanish on that shell. Thus the bottom integral up to r₀/4 supplies 1/r₀ after the quadratic gain. This cancels the r₀ from the ratio r₀/r₂ together with the d_z bound O(r₂). The three top test differences reduce each top pair pole by one. The resulting majorant for the retained top shapes on this region is
  C ∏ᵢ|xᵢ|⁻² ∏ᵢ<ⱼ|xᵢ−xⱼ|⁻¹.
On the full radial shell with r₀≥4b, not all top sites can approach the root. For an allowed collapsing subset, root+one top has degree 2<3, root+two top has degree 5<6, and a top-only pair or triple has degree at most 3<6 with every pair strictly subcritical. Simultaneous nested shells thus converge absolutely.

### Region r₀<4b
This region is invariant under bottom inversion. One can estimate each original summand before evenization separately. A full bottom-triangle cluster is not an independent small scale here: its radius b is comparable to the radius max(b,r₀) of the cluster formed by adjoining the nearest top site. In a dyadic collision-sector expansion these two scales are merged (their ratio is bounded below). Thus it suffices to audit the remaining scales.

A mark pair is cured by the displayed bottom determinant, which supplies a factor |c| in any nested scale where |c| is smaller than either remaining bottom distance. Other pair clusters and triples other than the full bottom triangle are strictly subcritical. A four-vertex cluster containing the mark can be marginal only when it has four induced edges: either the rectangle {0,1,3,4}, killed by the top difference z₀−z₁, or the bottom triangle plus the nearest top. Let R₄=max(b,r₀); if this latter cluster is hierarchically smaller than r₁, the cyclic cross proof yields an extra ratio R₄/r₁. A five-vertex cluster omitting a bottom vertex contains the entire top triangle, so the three top Vandermonde factors make it strict even if the mark is present. A five-vertex cluster containing all bottom vertices contains the two closest top sites and has radius R₅=max(b,r₁). The test contains at least one top relative difference, reducing its degree from 13 to 12 (real codimension 12). If this cluster is hierarchically smaller than r₂, the cyclic cross at the far top site gives another ratio R₅/r₂. Both corrections hold simultaneously when both four- and five-clusters are nested: the cyclic term with the nearest-to-farthest cross has ratio R₄/r₂, and the other term has the product (R₄/r₁)(R₅/r₂), comparable when the four-scale is independent (then R₅=r₁). In a sector where a quoted ratio is not small, the corresponding scales are merged instead. Factors from the bottom mark-pair wedge and the top Vandermonde persist independently in nested scales, since they use disjoint wedge factors or explicit differences. None of these estimates requires cancellation between the two cyclic terms in this region. Complete six-site collapse is excluded on the full radial shell. The strict margins of all independent collision scales prove absolute convergence by nested geometric-shell summation.

Finally, at fixed positive mark heat the ordinary selected-mark calculation allows an even cutoff under bottom inversion. After changing radial variables, the heat majorant integrated in the radial variable is 1/(4π|c|³), as in the q contact. The same bounds for the evenized expression justify dominated radial cutoff removal and the limit a→0, using bottom-inversion invariance of the Gaussian and the shell measure. Therefore the integral is the actual normalized selected-mark pairing, not merely an independent regularized prescription.
## Sharper arithmetic: π⁴p and π⁴q are real periods
Use the twelve shape coordinates (a₀,a₁,x₃,x₄), with top aᵢ centered, and use the top centroid t=(x₀+x₁+x₂)/3 as the three-real-dimensional fiber, rather than the earlier centroid difference d. Bottom inversion fixes t. The holomorphic chart Jacobian is still +3. By equivalent Euclidean norms the absolute bound on the evenized full shell is unchanged in these linear coordinates. By homogeneity, change variables shape=rω and t=r v, and apply absolute Fubini to integrate v before the radial integral. In each of the two bottom-inversion terms the fiber centers are x_{3+i}−aᵢ and the test factor d_z=t_z−(x₃+x₄)_z/3. Thus the fiber anti-one-form is given exactly by the differentiated moment I₁ minus the bottom-centroid holomorphic factor times I₀, applied to the three centers before imposing their coordinate dependencies. Keep the signed top Vandermonde and the original canonical wedge in both terms. Each term's fiber integral at fixed generic shape is itself absolute; it is their evenized combination that has absolute outer shape integral.

Let W_p denote that full evenized fiber coefficient, with probe included, stripping the same universal eight bare factors and the marked heat coefficient as for W in the interlayer note. No additional wedge permutation is needed if extracting the paired t anti components in the original canonical order. On ordinary shape S¹¹ the resulting exact representation is
  J = 3/(8192π⁵) ∫ W_p / |x₃−x₄|³ dσ.
The factor is twice the q formula's prefactor, since J is the full probe pairing. Both moment formulas have common π, and all logarithms are removed by the three endpoint derivatives. Thus W_p/π is algebraic, and the absolutely convergent integral defines π⁴J as a real Kontsevich–Zagier period. Since π⁴q is also such a period and J=26/45−12p−q, closure under sums, products and rational multiples gives π⁴p as a real period. This is an arithmetic class upper bound; it does not establish either period's value or membership/nonmembership in a zeta span.
## Independent direct replay
A direct 6×6 wedge implementation, the two cross-product terms, and rotation quadrature independently agree on 70 random shapes: maximum absolute differences 1.45×10⁻¹⁵ (determinant) and 1.24×10⁻¹⁶ (7×13 rotation cubature versus rank-four STF). A generic separated-bottom ray also confirms the expected O(b⁻⁵) evenized density (the analytic bound above is the proof). This does not give a numerical master estimate.
```python
import itertools as IT
from math import pi
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri, gamma
edges=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5))
pairs=list(IT.combinations(range(4),2))
pc=[(i,j,*[r for r in range(4) if r not in (i,j)]) for i,j in pairs]
perms=list(IT.permutations(range(4)))
def dot(a,b):return np.sum(a*b,axis=-1)
def trace(X):
    out=np.zeros((len(X),3,3))
    for i,j,k,l in pc:
        out+=dot(X[:,i],X[:,j])[:,None,None]*(np.einsum("bi,bj->bij",X[:,k],X[:,l])+np.einsum("bi,bj->bij",X[:,l],X[:,k]))/12
    return out
def stf(X,Y):
    g=np.einsum("bai,bci->bac",X,Y)
    out=sum(np.prod(g[:,np.arange(4),p],axis=1) for p in perms)/24
    T=trace(X);S=trace(Y)
    return out-(6/7)*np.sum(T*S,axis=(1,2))+(3/35)*np.trace(T,axis1=1,axis2=2)*np.trace(S,axis1=1,axis2=2)
def evaluate(x,avg,det=False):
    x=np.concatenate((x,np.zeros_like(x[:,:1])),axis=1)
    z=x[:,:,0]+1j*x[:,:,1]; u=x[:,:,2]
    r=[x[:,a]-x[:,b] for a,b in edges]
    d=(x[:,0]+x[:,1]+x[:,2]-x[:,3]-x[:,4])/3
    L=np.stack((d,*[x[:,a]-x[:,b] for a,b in ((0,1),(0,2),(1,2))]),axis=1)
    c=x[:,3]-x[:,4]; cr=np.linalg.norm(c,axis=1)
    rad=np.linalg.norm(x,axis=2)
    if det:
        rows=np.zeros((len(x),6,6),dtype=complex)
        for j,(a,b) in enumerate(edges):
            f=r[j][:,2]/np.linalg.norm(r[j],axis=1)**3
            g=-2*(r[j][:,0]-1j*r[j][:,1])/np.linalg.norm(r[j],axis=1)**3
            rows[:,j,2*a]=f;rows[:,j,2*a+1]=g
            if b<3:rows[:,j,2*b]=-f;rows[:,j,2*b+1]=-g
        B=-2*(u[:,3]*np.conj(z[:,4])-u[:,4]*np.conj(z[:,3]))/(rad[:,3]*rad[:,4])**3
        return -np.linalg.det(rows)*B/cr**3*np.prod(L[:,:,0]+1j*L[:,:,1],axis=1)
    r01,r02,r03,r12,r14,r25=r
    S=np.cross(x[:,3],x[:,4])
    A=np.stack([np.cross(r01,r03),np.cross(r12,r14),np.cross(r02,r25),S],axis=1)
    B=np.stack([np.cross(r02,r03),np.cross(r01,r14),np.cross(r12,r25),S],axis=1)
    R=np.prod([np.linalg.norm(v,axis=1)**3 for v in r],axis=0)*(rad[:,3]*rad[:,4]*cr)**3
    if not avg:
        def zz(y):return y[...,0]+1j*y[...,1]
        return -16*np.prod(zz(L),axis=1)*(np.prod(np.conj(zz(A)),axis=1)-np.prod(np.conj(zz(B)),axis=1))/R
    return (-256/9)*(stf(L,A)-stf(L,B))/R
X=np.random.default_rng(7).normal(size=(70,5,3))
u=evaluate(X,False,True);v=evaluate(X,False)
print("p determinant agreement, max abs",np.max(abs(u-v)))
assert np.max(abs(u-v))<2e-14
rows=[];ww=[]
cs,ws=np.polynomial.legendre.leggauss(7)
for z,w in zip(cs,ws):
    r=(1-z*z)**.5
    for ph in np.arange(13)*2*pi/13:
        u,v=np.cos(ph),np.sin(ph)
        rows.append([[z*u,-v,r*u],[z*v,u,r*v],[-r,0,z]])
        ww.append(w/26)
Xp=np.einsum("bmi,rij->brmj",X,np.array(rows)).reshape((-1,5,3))
num=evaluate(Xp,False).reshape((len(X),len(ww)))@ww
an=evaluate(X,True)
print("p STF rotation agreement, max abs",np.max(abs(num-an)))
assert np.max(abs(num-an))<2e-14
# compare evenization suppression pointwise on a nonsingular generic top.
Xt=np.repeat(X[:1],8,axis=0)
scale=2.**(-np.arange(6,22,2))
Xt[:,3:]*=scale[:,None,None]
Xr=Xt.copy();Xr[:,3:]*=-1
De=np.abs((evaluate(Xt,True)+evaluate(Xr,True))/2)
print("evenized p bottom shell rescaled density",De*scale**5)

```
Combining the audited affine space Q + Qζ(2) + Qp + Qq with the above period statements, π⁴ times every normalized bare connected four-loop T=H=1 Laman contact coefficient is a real Kontsevich–Zagier period. This is uniform over the four-loop census, not a bound on the zeta, MPL, elliptic, or other period weight/class in which each unscaled coefficient belongs.