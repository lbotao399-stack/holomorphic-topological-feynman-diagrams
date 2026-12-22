# Full finite-placement negative, actual scalene tube of radius 10^-10 at right r=.528

Reference is the true right source r=.528, apex fixed at disk origin; either outer tip may move independently by Euclidean disk ε≤10^−10. Every finite Lorentz placement of each resulting true shape is strictly negative. The previously verified ε=10^−7 apertures remain stronger on their respective subdomains but are not asserted for the full rotation/boost domain. For the formerly open aperture |λ|>3 (in fact all such placements), signed score after its own actual apex normalization is <−2.5×10^−5 g_ref², where g_ref is the full projected spread at the same exact finite placement of the unperturbed reference. This is not an unweighted absolute lower bound as v→0, and not a new Haar computation.

## Strict uniform right reference normalized margin

Use the [exact finite right-source proof](../k5_right_finite_no_positive_0528/README.md) for the chamber, and the [shifted dispersion proof](APERTURE_150.md) for the reference bound. At the exact r=.528 reference, for every finite placement with |λ|>3 the apex-normalized score is <−3.3×10^−5 g². Proof all order cases, beyond merely knowing the public finite sign theorem:
* Apex projected median, both tips transverse-toward: marker ratios of both tips are ≤1, and both are >.396. Subtract .39 times the unweighted triple; residual median still largest. The universal cone lemma and −Σ S_i≥g²/84 give margin .39/84. If both tips away, their ratio is <exp(R/2)<1.9 and normalized weights are ≥.67; apex-to-tip ratios <1.9 as well. The exact [1,2] cube decomposition then yields margin >.67·.1/84.
* Apex projected extreme, away tip projected median: previous exact weight inequality M≥F (away≥toward) and tip sum >.67+.396 imply that subtracting .06 times the unweighted triple leaves the cone M≥F≥0,A≤M+F; margin .06/84.
* Toward tip median, normalized gap s≤.39 or s≥.595: take the existing exact .528 score polynomials with the sharper local W_F bounds, and retain upper margin −.0002 on all convex endpoint tests, as confirmed by replay. This includes the negative far-score branch.
* Remaining toward-median chamber: use the exactly verified Kcrit(σ,b) decrease with b. At b=0 with normalized gap σ, let N0=q_apex(σ)∈(0,.264). The previously verified right Δ>.0235 at r=.528 implies N0−kD0≤−.0235/16, since the leading quadratic is evaluated on projected values (0,σ,1), whose sum of tip squares is ≥1. Thus 1−k/Kcrit(σ,b)≤1−k/Kcrit(σ,0)≤−.0235/(16·.264). At the actual point N>.006: use monotonicity of apex S/g² with s and evaluate s=.39 with its positive quartic and cosh remainder ≤(3/2)^6/(700·16). Hence S/g²=N(1−k/Kcrit)<−.006·.0235/(16·.264)<−.000033.
* A projected tie is a finite limit of these strict-order estimates; the quantitative nonzero g remains because the triangle is not collinear. Continuity here preserves the already quantitative inequality, not an unsupported global perturbation argument. Diameter H<1.9 at the reference, hence universal g²/84 bound as in the mid-core note.

## Uniform comparison at the same actual finite placement

Apex is fixed, so its exact transverse height and input rotation can be shared by both sources after axial shift. If |λ|>3, then v<.303. Cayley Lipschitz on disk radius .533 gives |δB_i|<10ε, |δQ_i|<67ε for B=Im Cayley and Q=|Cayley|². Here |B_i|<1.5,Q_i<11. For exact slopes x_i=2vB_i/(1+v²Q_i) this gives |δx_i|<39vε. Both projected slope magnitudes are <.83 by the true leg distance bound (perturbed tips still at disk radius <.529), hence |δℓ_i|<126vε by the atanh derivative. At reference max_i|B_i|≥sqrt(2)r/(1+r)²>.31 because the right directions are orthogonal. Therefore g_ref≥max_i|ℓ_i|>.30v and |δℓ_i|<420 g_ref ε. For paired configurations interpolating the projected coordinates directly, g≤(1+840ε)g_ref.

Each raw marked logweight moves less than 5.5ε by hyperbolic motion and beta derivative, so when normalized by its own apex the logweight moves less than 11ε. Reference tip normalized weights are <1.36, perturbed <1.37, and each absolute normalized weight difference is <16ε. With |X|,|Y|≤g<2, score derivatives are bounded by 8g and 16g respectively using sinh x/x≤sinh(2)/2<2, cosh(2)<4 and sinh(3)/2<5.1. Consequently |S_i|≤12g² by integrating radially in its arguments. Both X and Y change by at most 840 g_ref ε. Pairing the same physical placement, triangle estimates now give
    |S_pert−S_ref| ≤ [(1+2·1.37)·24·840(1+840ε)+2·16·12] ε g_ref² < 76000 ε g_ref².
At ε=10^−10 this leaves the strict stated bound. [The core](CORE_MARGIN.md) |λ|≤3 already holds for ε=10^−7 with its independent weight ratio margin, so the tiny tube indeed covers every finite placement. Noncollinearity of perturbed tips is immediate from their near-right radial directions at apex.

## Replay

Run the standalone .528 delta gate after strengthening the two displayed high/low boundary assertions as follows:
- replace the sign-positive-far branch condition by `assert max(val(q,s), val(q,s)+val(p,s)/4+(1+a+Q('.396'))*R/16)<-Q('.0002')`;
- in the negative-far branch retain `val(p,s)<0` and strengthen `-Q('.008')+(1+a+Q('.396'))*R/16<-Q('.0002')`.
Both changes independently replayed together with these standalone scalar comparisons:

```python
from fractions import Fraction as Q
q=Q
r=q('.528'); c=q('.826'); eps=q(1,10**10); v=q('.303'); d=q('.533')
assert (1+c)/(1-c)<q('1.9')**4 and 1/q('.67')<q('1.9') and 1+c<q('1.9')**2
assert q('.67')+q('.396')>1+q('.06')
assert q('.06')/84>q('.000033') and q('.39')/84>q('.000033') and q('.67')*q('.1')/84>q('.000033')
s=q('.39'); R=q(3,2)**6/700
assert (-1+3*s-s*s)/2-R/16>q('.006')
assert (-1+3*q('.65')-q('.65')**2)/2<q('.264')
assert q('.006')*q('.0235')/(16*q('.264'))>q('.000033')
assert 2/(1-d*d)<3 and 2/(1-d)**2<10
assert ((1+d)/(1-d))**2<11 and 2*d/(1-d*d)<q('1.5')
assert 20**2*11<67**2
assert 2*(q('.528')+eps)/(1+(q('.528')+eps)**2)<q('.83')
assert 1/(1-q('.83')**2)<q('3.22')
assert 2*(10+q('1.5')*v*v*67)<39 and 39*q('3.22')<126
assert 2*r*r/(1+r)**4>q('.31')**2
assert 2*q('.31')/(1+11*v*v)>q('.30') and 126/q('.30')==420
assert q('1.36')/(1-11*eps)<q('1.37') and q('1.36')*11/(1-11*eps)<16
assert q('2.72')**2+q('.138')<8 and q('2.7')**-2<q('.138')
assert q('2.72')**2/4<2 and q('2.72')**3/4<q('5.1') and 8+q('1.5')*q('5.1')<16
assert (1+2*q('1.37'))*24*840*(1+840*eps)+2*16*12<76000
assert q('.000033')-76000*eps>q('.000025')
print("PASS full-aperture negative scalene perturbation bounds")
```
