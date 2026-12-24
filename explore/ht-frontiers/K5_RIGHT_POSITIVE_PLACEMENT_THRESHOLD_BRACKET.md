# Right-isosceles placement sign transition: rigorous bracket, not a sharp threshold

For the true right-isosceles family a=(0,−r,ir), the placement integrand is pointwise nonpositive at every orientation when 0<r≤41/125=.328. Every r≥11/20=.55 has both signs at two explicit finite orientations; this strengthens the older .65 threshold. These statements are prior to Haar integration. The actual full Haar sign separately remains negative for the all-right family. A first-appearance infimum for positive placements lies strictly between .328 and .55 (both endpoint tests have strict scalar margins), but monotonicity of the positivity set and uniqueness of a transition are not established. The explicit tuned orientation path is continuous in r and goes from negative at .328 to positive at .55, hence has at least one genuine finite-orientation sign zero in that open interval.

## Absence up to .328

Right true leg R=log((1+r)/(1−r)), C=cosh R, hypotenuse H from cosh H=C². Opposite side marker range is [β(R),β(H)]. Transverse Busemann factor gives positive weight ratio ≤ exp(H/2), so W_max/W_min≤ exp(H−R/2) J1(m_H)/J1(m_R), m_d=exp(−2d). The universal 2:1 signed score lemma proves no positive placement when this ratio ≤2; r≤.325 follows from the analytic endpoint comparison given below. For r∈[.325,.328], H−R/2 increases (right H_R′≥sqrt 2), m_H decreases, m_R decreases. Thus uniform exp(H−R/2)<193/100, m_H>135/1000, m_R<26/100. Exact endpoint verification: at r=41/125, e^H<2713/1000 by cosh comparison; this puts both first two strict bounds in place. At r=13/40, m_R=(27/53)²<26/100.

Under the unweighted x² sqrt(1−x²) expectation, moments x²,x⁴,x⁶ are 1/2,5/16,7/32. Expand sqrt(1−mx²) to second order; all subsequent coefficients subtract and their magnitudes are ≤1/16 from third onward. Then from upper m_R=M and lower m_H=m,
    J1(m_H)/J1(0) ≤1−m/4−5m²/128,
    J1(m_R)/J1(0) ≥1−M/4−5M²/128−7M³/[512(1−M)].
Hence W_max/W_min is strictly bounded by 1.9993768546 (<2 by an exact rational inequality), proving the pointwise statement. The bound remains strict under a small radial increase by continuity, so not merely a closed-bound endpoint coincidence.

## Uniform presence of positive placements for r≥.55

Use score and Cayley setup in [the exact orientation and score convention](K5_RIGHT_SOURCE_OPPOSITE_FINITE_PLACEMENTS.md). Let δ=1−r, u=δ²/[4(1+r²)], v=δ²/10. Positive orientation rotates by −2atan u then applies z=i and finite v. Negative orientation omits rotation, at same z=i,v; negative tied-score proof works at all r>0. For positive orientation define B0=2r/(1+r²), k=(1−r²)²/[16(1+r²)²], t=rδ²/(1+r²)². Then B_L=B0/[2(1+k)], B_F=B0(1−u²)/(1+u²+t), v² Q_L≤(1−r²)²/100, Q_F≤1. At r≥.55, u²<.0016, k<.018, t<.066 monotonically decreasing, v≤.02025. The projection ratio s=g_L/g_F is in (.49,.537), g=g_F<.041 and >.15δ². For the lower s bound use t>.05 on [.55,.60], and k<.014, v²Q_L<.0041, x_F≤.032 on r≥.60; apply x≤atanh x≤x/(1−x²). For upper s, use (1+.0016+.066)/(2(1−.0016)) times (1+.02025²)/(1−.0405²)<.537. The lower g bound follows B_F>.78 uniformly.

### Positive weights, using only radial endpoint inequalities

Let η(C)=e^(R−H) C=[1+tanh R]/[1+tanh H]≤1. Long weight squared ≤η(C)·L(r), with
    L(r)=δ²/(1+r²)·(1+k)·(1+(1−r²)²/100),
since J ratio≤1 and (K_L/K0)^(1/2)≤1+v²Q_L. This L decreases in r. For r≥9/16, L(9/16)<.389². For [.55,9/16], η(C)≤[1+T(9/16)]/[1+tanh H(.55)]<.948 and .948 L(.55)<.389². So W_L<.389 W0.

Far weight squared ≥η(C)·j²·(1+t/(1+u²))·.998, where j=(1+sqrt(1−m_R))/2 lower-bounds J1(R)/J1(H) by the chord bound using mean x²=1/2, and (K_F/K0)^(1/2)>.998 from v≤.02025 and B_F≤1. Each row of the following rational table gives a lower j, upper (1+tanh H), and lower t/(1+u²) throughout its radial interval; all are verified by substitution of relevant endpoints after monotonicity (T and H increasing, m_R and t decreasing, u²<.0016):
    r interval       j lower   1+tanh H upper    t/(1+u²) lower
    [.55,.575]       .978      1.970             .0580
    [.575,.60]       .981      1.976             .0517
    [.60,.65]        .984      2                 .0392
    [.65,.70]        .988      2                 .0282
    [.70,1)          .992      2                 0
In each row [1+T(r_lo)]·j²·(1+t_lower)·.998/(H_upper)>.97². Thus W_F>.97W0. Also W_F<1.04W0 by η≤1, J ratio≤1, K_F≤K0, and 1+t/(1+u²)<1.066.

### Correlated projected scores, not separate extrema

At positive orientation l=(0,s g,g) up to reversal. For |Y|≤g<.041, cosh(3Y/2)−1≤1.126Y², so S≥X²/2−.626Y². The far score is positive throughout the above s range. Combining two extrema with their actual weight lower ratio gives
    (S_apex + .97 S_far)/g²
      ≥ [(1+s)²+.97(2−s)²]/8−.626[(1−s)²+.97s²].
This is a concave quadratic in s; both endpoint values at s=.49,.537 exceed .24535. Median score ≥−.626g² and W_L<.389W0, so total >(.24535−.626·.389)g²W0>.0018g²W0. This proves uniform positive orientation already from .55. An independent simple exact r=.55 witness uses v=.001 at the same u; see the rational checker below.

Actual shape moves ε=δ⁵/10^6 preserve both signs with these optimized witnesses. Positive margin >.0018·.15²δ⁴W0; unrotated negative margin >.008δ⁵W0 since g>.16δ², W_F<W0, W_L>.65δW0 (chord J ratio and exp((R−H)/2)sqrt C give >.93, dividing by sqrt(1+r²)≤sqrt2). In either placement each unsigned mark score sum <2.01, total unsigned mass <5W0. Perturbation cost <75ε W0≤.00003375δ⁴W0 and <.000075δ⁵W0, below both margins. In particular there are genuine nearby scalene sources with both placement signs.

## Standalone exact rational r=.55 witness (no shape mesh)

```python
from fractions import Fraction as F
r=F(11,20);u=F(81,2084);v=F(1,1000)
c=(1-u*u)/(1+u*u);ss=2*u/(1+u*u);K0=(1+v*v)**2
def data(a,b):
 D=(1+a)**2+b*b;A=(1-r*r)/D;B=2*b/D;Q=((1-a)**2+b*b)/D
 K=(1+v*v*Q)**2-(2*v*B)**2;x=2*v*B/(1+v*v*Q)
 return A,K/K0,x
AL,KL,xL=data(-r*c,r*ss);AF,KF,xF=data(r*ss,r*c)
assert xL/xF*(1-xF*xF)>F(524,1000)
assert xL/xF/(1-xL*xL)<F(526,1000)
assert xF/(1-xF*xF)<F(2,1000)
assert AL>F(338,100) and KL<F(1001,1000)
assert AF<F(503,1000) and KF>F(999,1000)
assert F(999,1000)**2/F(503,1000)>F(14,10)**2
assert F(1001,1000)**2/F(338,100)<F(545,1000)**2
C=(1+r*r)/(1-r*r);er=(1+r)/(1-r);e=er/F(711,1000)**2
assert C*C>(e+1/e)/2
assert F(9,8)/(1-F(3,16)*F(2,1000)**2)-F(1,2)<F(626,1000)
assert F(762,1000)**2/2-F(626,1000)*F(476,1000)**2>F(148,1000)
assert F(737,1000)**2/2-F(626,1000)*F(526,1000)**2>F(98,1000)
m=F(148,1000)+F(711,1000)*(F(14,10)*F(98,1000)-F(545,1000)*F(626,1000))
assert m==F(297733,100000000)>0
```
This combines common β slope upper .711 with the lower (negative) combined long/far marked contribution, rather than demanding separate β lower. The unrotated negative witness is the universal tie construction above.

## Analytic small-opening and radius comparison used below 0.325

## Improved physical weight bound

Let m=e^(-2D) and let E_m denote expectation under density proportional to x² sqrt(1−x²) sqrt(1−mx²) on [0,1]. Since the tilt sqrt(1−mx²) decreases with x while x² increases, E_m[x²]≤E_0[x²]=1/2. The covariance sign follows directly by integrating (f(x)−f(y))(w(x)−w(y))≤0 against two copies of the untilted measure. Differentiate the actual β(D)=e^(D/2) J1(m)/π under its defining integral:
(log β)'(D)=1/2+m E_m[x²/(1−mx²)]≤1/2+m/[2(1−m)]=(1+coth D)/4.
Hence, if D=max true side and d=min true side>0, then β(D)/β(d)≤exp((D−d)/4)(sinh D/sinh d)^(1/4). The transverse Poisson/Busemann factor contributes ratio ≤e^(D/2), so the universal 2:1 signed score lemma applies whenever
    e^(3D−d) sinh D / sinh d ≤16 .
A strict projected gap implies strict signed placement; a nonconstant source has such a Haar-open set by the existing score geometry proof.

## Monotone endpoint reduction

R=2 artanh r (leg), H=2 asinh(s sinh R) (base), s=sin(θ/2). For fixed R, F=e^(3D−d) sinh D/sinh d decreases with H on H≤R, and increases with H on H≥R. Thus check smallest and largest openings only.
- Lower endpoint s=1/3 has H<R throughout r≤49/100 because 2s²(cosh R+1)<1. Its log F =3R−H−log(2s sqrt(1+s²sinh²R)) has positive derivative: H'≤2 and s²sinhR coshR/(1+s²sinh²R)<1 (since sinhR(coshR−sinhR)<1/2).
- Upper endpoint uses s≥1/2, giving H≥R and H'≥2s≥1. Thus log F=3H−R+log(2s sqrt(1+s²sinh²R)) has strictly positive derivative in R. Rational upper caps in s can only increase F.

At r=49/100, lower endpoint s=1/3 has e^H>23/10, sinh R/sinh H<25/18, and e^R=149/51, hence F<(149/51)^3(10/23)(25/18)<16. Upper endpoint witness table (r_max, cap s², upper e^H, upper sinhH/sinhR):
    (13/40, 1/2, 269/100, 8/5)
    (41/100, 7/20, 3033/1000, 137/100)
    (49/100, 1/4, 27/8, 6/5).
Here sin²(π/5)=(5−sqrt5)/8<7/20. Each row certifies each bound simply by t=2r/(1−r²), C=1+2s²t²; compare C<(upper_e+1/upper_e)/2, 4s²(1+s²t²)<upper_ratio², and upper_e³ upper_ratio (1−r)/(1+r)<16. The worst of these exact rational upper F values is the middle row (<15.994502); the other two <15.865901 and <15.790159 respectively. Thus no placement sign inference depends on approximated trigonometry.


## Minimal rational checker

```python
from fractions import Fraction as F
r=F(49,100);t=2*r/(1-r*r);e=F(23,10);k=F(25,18);s2=F(1,9)
assert 1+2*s2*t*t>(e+1/e)/2
assert 4*s2*(1+s2*t*t)>1/k**2
Q=[((1+r)/(1-r))**3*k/e]
for r,s2,e,k in [(F(13,40),F(1,2),F(269,100),F(8,5)),(F(41,100),F(7,20),F(3033,1000),F(137,100)),(F(49,100),F(1,4),F(27,8),F(6,5))]:
 t=2*r/(1-r*r)
 assert 1+2*s2*t*t<(e+1/e)/2 and 4*s2*(1+s2*t*t)<k*k
 Q.append(e**3*k*(1-r)/(1+r))
assert max(Q)<16*(1-F(116,400000))
```
