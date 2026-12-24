# Cold replay: mixed four-terminal real displacement

The closed all-source formula, heat power count, positivity and convergence are in [the displacement formula](MIXED_FOUR_TERMINAL_REAL_DISPLACEMENT.md). This supplement pins source conventions, gives a nonzero source/displacement mixed coefficient, and states what the displaced K cut does and does not imply.

## Pinned normalization

Canonical base a2a2f09724735498075b8050a9ec0b02d33f87c7 in lbotao399-stack/holomorphic-topological-feynman-diagrams contains code/htk/CONVENTIONS.md (blob 3e5a08298ffb5686863192e8f3f980337f9352e0), code/htk/brute.py (blob 0534d66ec30d7afee2ef216d1bbb84efb1750574), and sources/LLC_main.tex (blob db6b3994c61a469268e57b71bf426cc1281b4a10). The first defines an ordered oriented edge list, root/source convention and sign under reordering. The last distinguishes a positive vertex plane wave from the negative independent edge-displacement phase: lines 1868–1871 and 1904–1919 use exp(+λ_v x_v) for insertion at a moving vertex; the current representation has exp(−Σ y_e z_e) for an entirely different, fixed edge displacement. Use the positive coefficient β_i of the actual vertex coordinate in exp(β_i Z_branch). If the chosen graph input coordinate equals that coordinate, β_i=λ_i with no extra minus. If another convention packages a sign or coordinate scale into a physical operator source, apply it explicitly to β_i; the graph-level conditioning cannot determine an operator-dependent sign. In the previously audited ordered graph orientation the calibrated equal-real-pin coefficient is −3π conjugate(x−y) J/64 multiplying λ_1λ_2λ_3. The all-source formula uses exactly the same −3π/64 and explicit graph-source product, and no displacement-dependent sign. This calibration is not claimed to be a second independent derivation of the original graph normalization from the pinned code.

## Exact nonzero representative mixed Taylor term

Put holomorphic pins (0,1,2,i), with real-topological pins (0,ε,0,0), and differentiate the normalized source-product quotient with respect to β_r at zero source. Write the conjugate holomorphic centre as B=q+2s−it and D=−1. Here central real mean is q ε and Q_ε=Q_0+q(1−q) ε². The relevant polynomials are F(U)=B ε U³−U⁴ and G(U)=−ε U³. The average branch derivative of Φ is (conjugate B+2)/2 and that of L_c is 1/2. Therefore the coefficient of ε² in that derivative is
[(conjugate B+2)/2][q(1−q)+2Bq−4q²]/Q_0² + q/Q_0.
The second term is the contribution from the complex Gaussian mean shift; it would be lost by keeping only the phase. At p=q=s=t=1/4, Q_0=7/8 and the coefficient is exactly 85/98−17i/98. The bracket contains no graph prefactor yet; for the actual amplitude multiply by −3π/64 and restore the three graph-source factors before interpreting Taylor degree.

The direct check below performs Gauss–Hermite quadrature of all three real central coordinates and Gauss–Laguerre radial quadrature before taking an ε finite difference. It never invokes the Wick-reduced formula in the raw branch. Three Hermite nodes and three Laguerre nodes are enough for this particular derivative before the finite difference: the factors are polynomials in the Gaussian variables of degree at most four in each coordinate, and after multiplying by the squared Laguerre variable the radial dependence is polynomial of degree at most two. The branch phase derivative is linear in its split variable, so its midpoint integral is exact. Nonzero numerical integration uses the original Dirichlet stick-breaking quadrature, not a new parametric solution or an interval enclosure.

```python
import numpy as np
import sympy as S
from scipy.special import roots_hermite, roots_laguerre, roots_jacobi

q=S.Rational(1,4); B=(3-S.I)/4; Q=S.Rational(7,8)
assert S.expand((S.conjugate(B)+2)/2*(q*(1-q)+2*B*q-4*q*q)/Q**2+q/Q)==(85-17*S.I)/98
x,xw=roots_hermite(3); xw/=np.sqrt(np.pi)
l,lw=roots_laguerre(3)

def raw(q,B,Q,e):
    Qe=Q+q*(1-q)*e**2
    out=0j
    for ll,wl in zip(l,lw):
        root=np.sqrt(Qe/ll)
        for j,wj in zip(x,xw):
            for k,wk in zip(x,xw):
                Z=np.conjugate(B)+root*(j+1j*k)
                for f,wf in zip(x,xw):
                    U=q*e+root*f
                    F=(-U)**3*(U-e*np.conjugate(Z))
                    out+=wl*ll**2*wj*wk*wf*(Z+2)/2*F
    return 4*out/(3*Qe**3)

def reduced(q,B,Q):
    return (np.conjugate(B)+2)/2*(q*(1-q)+2*B*q-4*q*q)/Q**2+q/Q

def simplex(n,e):
    z,w=roots_jacobi(n,2,.5); ps=(z+1)/2; w=w/2**3.5
    z,a=roots_jacobi(n,.5,.5); qs=(z+1)/2; a=a/2**2
    z,b=roots_jacobi(n,0,-.5); ss=(z+1)/2; b=b/2**.5
    vals=[0j,0j]
    for p,ww in zip(ps,w):
        q=(1-p)*qs[:,None]; s=(1-p)*(1-qs[:,None])*ss[None,:]; t=1-p-q-s
        B=q+2*s-1j*t; Q=p*q+4*p*s+p*t+q*s+2*q*t+5*s*t
        wt=ww*a[:,None]*b[None,:]
        vals[0]+=np.sum(wt*reduced(q,B,Q))
        vals[1]+=np.sum(wt*(raw(q,B,Q,e)-raw(q,B,Q,0))/e**2)
    return vals
e=1e-4
f=(raw(.25,.75-.25j,.875,e)-raw(.25,.75-.25j,.875,0))/e**2
assert abs(f-(85-17j)/98)<2e-7
c,r=simplex(32,e)
assert abs(c-r)<2e-7 and abs(c)>0.1
print(f,c,r)
```
At order n=32 the integrated exact-coefficient quadrature is −0.18965508476988824−0.08993760150465312i, while raw ε=10^−4 gives −0.18965507782254834−0.08993760168592094i. At n=64 the corresponding figures are −0.19184895653901918−0.08993733199291622i and −0.19184894942878616−0.08993733216421697i. Dependence of the real part on quadrature n reflects an endpoint convergence rate; these are matching finite-rule checks, not certified asymptotic displayed digits.

## Precise period scope for the displaced K

For one topologically displaced terminal and three collinear real holomorphic base pins (with the displaced terminal's real holomorphic projection taken as zero), K(σ)=∫w/Q_σ² is the differentiated Stieltjes transform of a density on the same six-line double cover as J. The inner K density has additional rational factor 1/V on the affine simplex chart, where V is base-pin variance. This chart does not control extra poles at projective infinity. The closed-simplex real integral converges because the only V zeros on its closure are vertices and the inherited weight supplies integrable radial powers. This is a meromorphic relative/improper period when the cap meets V=0, not a proved absolute primitive compact K3 period. In particular there is no inferred equality between the primitive projections of C and C̃. With the usual upper-minus-lower jump, K(-h+i0)−K(-h−i0)=−2πi C̃'(h) above all thresholds. This follows by differentiating its once-subtracted first-power Stieltjes transform there (or by the standard second Cauchy distribution). The full displaced collinear terminal amplitude has jump proportional to C+4h C'+(4/3)h² C''−(2/3)h C̃' at η=0. A rank lower bound for the scalar C does not by itself prove absence of primitive cancellation in this combination.

### Analytical nonvanishing of the integrated source derivative
Writing B=b−it with b=q+2s, the imaginary part of the displayed exact ε² coefficient is −q t(3+5q)/(2Q_0²), strictly negative throughout the open simplex. The mean-shift contribution q/Q_0 is real. This gives exact integrated nonvanishing independently of the finite quadratures, and the finite-rule replay separately checks the mean-shift contribution. The sign asserted here is for the source-product quotient before multiplying by −3π/64.