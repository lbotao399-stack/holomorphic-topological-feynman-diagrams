# Generic subordinate logarithms and exact rational witnesses in five-terminal height trees

Use the actual five-terminal cut in the normalization of [the five-terminal height cut](FIVE_TERMINAL_HEIGHT_CUT_NONVANISHING.md), with all unmoved pins in a strict short arc. The two extreme pins expose the midpoint of their chord from zero, and the Dirichlet radial density at that unique maximum has exponent β=7/2−d. Let q*=sin²θ, σ₀=−1/q*, ε=1+σq*, λ=1/q*, L=1+σ₀<0, s=q*−q, and D=1+σq. On the local sheet study C₅/√σ. Multiplication back by √σ and by the physical odd-terminal prefactor ℓ=−σ is analytic and nonzero at σ₀. The residue signs below refer specifically to C₅/√σ. The exposed pair contains d=1 or d=2 direct pins. In either case the following exact examples establish genuine subordinate logarithms and, by analytic dependence, generic nonvanishing of their first log coefficient on the indicated N5 configuration chambers.

## Fixed-kernel residue formula

At σ=σ₀ take t=σ₀q=−1+λs, D=λs. The three nonintegrable candidate denominator components of the normalized angular multiplier are
√q [−(35/4)L² t² D^−9/2
 + ((25/2)L² t−(15/4)L(t−1)) D^−7/2
 + (−(15/4)L²+(3/4)L(3−1/t)+3/(4t)) D^−5/2 ].
This follows from p=2 differentiating −t^(5/2)D^−5/2 twice, p=1 differentiating (3/2)t^1/2(t−1)D^−5/2 once, and p=0 multiplying (3/4)t^−1/2D^−5/2; the common division by √t and multiplication by √q implement √σ. It is the exact full fixed-q expression at this σ, with all three Wick orders included.

If ρ(q*−s)=B s^(β−1) times an analytic unit and β=7/2−d, let R₀ be the coefficient of s^−1 in its product with the displayed multiplier. Termwise radial expansion around s=0 yields a finite pole part followed by −R₀ log ε and bounded analytic terms. Indeed each retained monomial reduces to an incomplete beta scaled by D=ε+(−σ)s. Those with integrand at ε=0 of order s^−m,m≥2 generate only leading pole powers and bounded analytic upper-end terms; those of order s^−1 yield −log ε with coefficient exactly their residue at σ₀, since their rescaled large-variable integrand starts at t^−1. Terms more regular at s=0 are uniformly bounded. Keeping enough Taylor coefficients makes this subtraction justified by ordinary integrable bounds. Smooth analytic dependence on σ in prefactors cannot introduce another order-zero logarithm from a more divergent monomial. Leading pole order is 1+d from the general short-arc theorem.

## Coalesced inactive pairs for evaluation, then physical distinct splitting

Fix θ=π/3 so q*=3/4, λ=4/3, L=−1/3. The exposed endpoints e^(±iθ) are always distinct. Put the two remaining unmoved pins at the arc center 1 for the auxiliary density calculation; subsequently split them into distinct nearby pins on the arc. Let x be their total share, y=Im Z, w=y², and v=b x+δ²x² with δ=1−cosθ=1/2, b=2cosθ δ=1/2, so s=v+w. The endpoint shares are [(1−x)±y/√q*]/2. Group the inactive Dirichlet parameters, leaving x^(A−1) dx times the two active factors. Inverting v gives x=2v−2v²+4v³+O(v⁴), dx/dv=2[1−2v+6v²−20v³+O(v⁴)].

### d=1: one direct and one subdivided exposed

The two inactive pins are one direct and one subdivided, hence A=2. The average of the active ratio over the two y signs is [1−w/(q*(1−x)²)]^−1/2. Factoring x dx into a constant times v dv, the remaining planar weight through quadratic order is
1−3v+w/(2q*)+10v²+[1/(b q*)−3/(2q*)]vw+3w²/(8q*²).
The Dir(2,1/2) moments for (v/s,w/s) are (4/5,1/5) and quadratic (24/35,4/35,3/35). Hence
ρ(q*−s)=B s^(3/2)[1−(34/15)s+(734/105)s²+O(s³)].
In D=λs coordinates, the density analytic factor times √q/√q* has linear coefficient −11/5 and quadratic coefficient 163/35. For the fixed-kernel s^-1 coefficient, select the quadratic term of the D^-9/2 numerator, linear term of the D^-7/2 numerator, and constant term of the D^-5/2 numerator, with this common density factor. Their respective contributions, after stripping B√q* λ^−5/2, are −88L²; 40L²−(81/4)L; −(15/4)L²+3L−3/4. Sum gives −(207/4)L²−(69/4)L−3/4=−3/4 at L=−1/3. Thus R₀=−(3/4)B√q* λ^−5/2≠0.

### d=2: both exposed pins direct

The inactive pins both have shape 1/2, so A=1. Their grouped weight form is dx, and the active factor is √[(1−x)²−w/q*]. Factoring the radial leading term into dv times w^−1/2dw, the remaining weight through cubic order is
1−4v−w/(2q*)+12v²−w²/(8q*²)−40v³−(2/q*)v²w−vw²/(2q*²)−w³/(16q*³).
The Dir(1,1/2) moments are linear (2/3,1/3), quadratic (8/15,2/15,1/5), and cubic (16/35,8/105,2/35,1/7). Hence
ρ(q*−s)=B s^(1/2)[1−(26/9)s+(286/45)s²−(3508/189)s³+O(s⁴)].
In D=λs coordinates the density factor times √q/√q* has coefficients in orders 1,2,3 equal to −8/3, 68/15, −988/105. Select cubic, quadratic, linear terms from the respective kernel numerators. Their contributions after stripping B√q* λ^−3/2 are 185L²; −90L²+44L; 10L²−(29/4)L+5/4. Sum gives 105L²+(147/4)L+5/4=2/3 at L=−1/3. Thus R₀=(2/3)B√q* λ^−3/2≠0.

## Distinct splitting and genericity

In both calculations the local maximum only uses the two exposed endpoint shares. The inactive scale coefficients b_i=2cosθ(cosφ_i−cosθ) are strictly positive throughout the open arc, including inactive collisions. The analytic radial-density construction through the change from y² and weighted inactive shares to s proves real-analytic dependence of each Taylor coefficient on θ and the inactive angles, also across their coincidences, with the fixed integrable Dirichlet angular weights. Hence R₀ is real analytic on the connected parameter domain 0<θ<π/2, |φ_i|<θ; since the above exact evaluation is nonzero, its zero set has empty interior. For every sufficiently small split of each witness to distinct pins R₀ stays nonzero, as does the physical direct chord (already nonzero even at the inactive coalescence). This proves generic subordinate logs in both N5 chambers with at least one direct exposed endpoint. It does not assert the result for every point, every odd terminal count, or the different q*=1 boundary/interior-origin geometries. No differential-rank consequence is claimed.

## Exact noncoincident rational witnesses

All four unmoved pins have rational complex coordinates. Take the exposed pair (3±4i)/5 and the strict interior-arc pair (4±3i)/5. Case d=1: assign the plus pin of each pair direct and the minus pin subdivided. Case d=2: assign both exposed pins direct and both interior-arc pins subdivided. The moving-height pin remains at holomorphic zero. Here q_*=16/25, σ₀=−25/16, λ=1/q_*=25/16 and L=1+σ₀=−9/16. Every pin is distinct, and the physical direct chord and odd-N physical factor ℓ=−σ are both nonzero at this spectral point. The following computation uses the full fixed N5 residue kernel in the first section above.

## Direct angular expansion with exact rational moments

Let x be the total share of the two inactive interior-arc pins and a their normalized plus fraction. Define
q_*=Q₀=16/25, b=2(3/5)(4/5−3/5)=6/25, η=(4/5−3/5)²/b²=25/36,
v=bx+(4/5−3/5)²x², w=y², s=v+w, y=Im Z.
Then
x=(v/b)(1−ηv+2η²v²)+O(v⁴),
dx=b^−1(1−2ηv+6η²v²−20η³v³+O(v⁴))dv.
The two exposed shares equal (1−x±u)/2, where u=y/√Q₀−μx and μ=(3/4)(2a−1). The angular variable a is independent of v,w before applying the two active weights: it has Beta(3/2,1/2) in d=1 and Beta(1/2,1/2) in d=2. Thus M=Eμ=3/8 in d=1 and M=0 in d=2, and M₂=Eμ²=9/32 in both. Sum both signs of y before Taylor expansion.

In d=1 the active weight is √[(1−x+u)/(1−x−u)]. After averaging y signs and a the Taylor polynomial through total degree two in x,w is
1−Mx+w/(2Q₀)+(−M+M₂/2)x²+(1−3M/2)wx/Q₀+3w²/(8Q₀²).
Multiply by x dx and factor v dv/b²; the residual x dx multiplier is 1−3ηv+10η²v² to this degree. Substitute the displayed x-series in the other factor.

In d=2 the active weight is √[(1−x)^2−u²] (a harmless constant from halving the active shares is in B). After averaging it gives through total degree three
1−x−w(1+x+x²)/(2Q₀)−(M₂/2)x²(1+x)
−w²(1+3x)/(8Q₀²)−(3M₂/4)wx²/Q₀−w³/(16Q₀³).
Multiply by dx with constant b^−1 factored, using the same x-series; now the unweighted radial Dirichlet pair is (1,1/2) rather than the (2,1/2) of d=1.

For reproducibility, the last step maps each monomial v^i w^j to (A)_i(1/2)_j s^(i+j)/(A+1/2)_(i+j), where A=2 for d=1 and A=1 for d=2. Reading ρ(q*−s)/(B s^(β−1)) gives the exact rows in powers of s:
d=1, β=5/2: [1, −265/96, 1436375/387072].
d=2, β=3/2: [1, −3425/864, 749875/165888, −5066790625/334430208].
No limit or sign estimate is used in these rows.

## Exact residue check

Convert s=D/λ in the density polynomials and multiply by √q/√q_*=(1−D)^1/2. The resulting rows in powers of D are
d=1: [1, −34/15, 2153/945];
d=2: [1, −82/27, 1213/405, −23692/5103].
For each row multiply this common factor into the three fixed cut numerators (write t=D−1):
−(35/4)L²t²;
(25/2)L²t−(15/4)L(t−1);
−(15/4)L²+(3/4)L(3−1/t)+3/(4t).
Select degrees (2,1,0) for d=1, or (3,2,1) for d=2. The separated output is
d=1: [−11073/512, 12591/512, −3711/1024], sum −675/1024;
d=2: [87197/2304, −65893/1536, 45317/4608], sum 153/32.
Thus the s^-1 residue R₀ is the indicated sum times the positive B√q_* λ^−β, exactly nonzero. The actual normalized expansion contains −R₀ log(1+σ q_*) below the pole part; restoring the chord and analytic nonzero ℓ and √σ factors cannot remove it. These are physical noncoincident rational-circle examples, not claims about closed definite special values or rank.

## Both exposed pins subdivided (d=0), and all-three comparison

Use the same four distinct rational pins, now assigning both exposed pins (3±4i)/5 subdivided and both interior pins (4±3i)/5 direct. Inactive shares have total A=3 and their individual shape is 3/2. The two active weights multiply to [(1−x)²−u²]^−1/2 up to the constant already included in B. Averaging y signs, the only linear-degree terms in (x,w) are 1+x+w/(2Q₀), independently of the inactive asymmetry moments. The inactive Jacobian x²dx has factor (v²/b³)[1−4ηv+O(v²)]dv. Thus the radial multiplier's linear term before the beta average is (1/b−4η)v+w/(2Q₀). The Dir(3,1/2) mean (v/s,w/s)=(6/7,1/7) gives
ρ(q*−s)=B s^(5/2)[1+(125/96)s+O(s²)],
because 1/b−4η=25/18. Upon s=D/λ and multiplication by √q/√q_*=(1−D)^1/2, the density row is [1,1/3].

With β=7/2, select numerator degrees (1,0) from the D^-9/2 and D^-7/2 Wick terms; the D^-5/2 term is already integrable at leading s. The two residue contributions after stripping B√q_* λ^−7/2 are (175/12)L² and −(25/2)L²+(15/2)L, respectively. Their sum is (25/12)L²+(15/2)L=−3645/1024 at L=−9/16. There is a genuine subordinate logarithm after the leading simple pole, with the physical direct chord and ℓ factor both nonzero. The calculation is at distinct rational coordinates throughout.

For the same four rational pins, all exposed endpoint assignments are now witnessed: d=0,1,2 have respectively leading pole orders 1,2,3 and exact log residues after stripping their respective positive B√q_* λ^−β of −3645/1024, −675/1024, 153/32. The coefficient of log itself is the negative of the stated residue. These exclude a locally meromorphic/algebraic cut in all three examples. They do not by themselves exclude elliptic representations, since elliptic periods can also have logarithms, or prove any rank classification.
