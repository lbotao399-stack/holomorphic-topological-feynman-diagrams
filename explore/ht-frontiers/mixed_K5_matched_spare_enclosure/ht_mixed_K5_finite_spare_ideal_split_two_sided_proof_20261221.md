# Portable finite two-sided physical spare-height tail for fixed mixed K5

Canonical real fixed mixed K5 at Schwinger label 2244343341.
For the actual moving contribution of P+Q in spare height Ru<h,
and also for its mode0 component alone, the following are
directed genuine finite bounds, not evaluation of an asymptotic:

| h | strict lower | strict upper |
|---:|---:|---:|
| .01 | .0039961088075558 | .031930698634203 |
| .005 | .0023875319358031 | .009712231355987 |
| .002 | .0010749291035354 | .002350923548739 |
| .001 | .0005623234772244 | .000909795858596 |
| .0005 | .0002885539315478 | .000385870014534 |

In particular the former verified .001 spare upper .009704936459574
improves by a factor exceeding 10.6. These are standalone tail
bounds, not subtractions from the existing full-period certificate.
A new positive compact complement would have to be recertified
before changing the full period bracket.

Write Pu,a for physical Poisson kernels, same normalized profiles
and prefactor 128 sqrt(pi) as the previous physical rim proof.
Let B denote the reduced two-site spare leading coefficient integral:
its independently proved directed interval is
[.013467778404685252,.013641056484580225], from the companion
Fermi pair proof and finer replay. Use B exactly as a positive
auxiliary integral, with those certified bounds; no limiting
asymptotic approximation to the original tail is used.

## Common balance and radial facts

Balances to W_x,W_y,W_u of anchor weights (9/8,9/8,1),
(9/8,9/8,1),(5/4,5/4,1) are achieved by exact damped Poisson ratios:
[
 F_x=e^{-h_{xu}}(P_0(x)/P_0(u))^{3/8}(P_3(u)/P_3(x))^{5/8},
 \quad
 F_y=e^{-h_{yu}/2}(P_0(y)/P_0(u))^{3/8}(P_3(u)/P_3(y))^{1/8}.
]
Both are <=1. With r=Ru, the more useful direct inequality
from R/4<=P<=1/R and height separation is
[
 F_xF_y\le
 2\sqrt{2}\,r^{3/2}R_x^{-2}R_y^{-1}
 (P_3(u)/P_0(u))^{3/4}.
]
This is not an expansion. For the two retained balanced profiles,
the prior explicit two-Poisson marginal is <=2^(-1/4) times
(M(R)=\min(1,a+bR^{1/4}+cR)), with a=1/2,
b=(2/sqrt(3))^(1/4)/2 and c=(1+sqrt(3)+pi/2)/(2pi).
The spare balanced radial marginal is <= (A+C\sqrt r+E r)
per unit dr, where A=1/(2 sqrt(2)), C=sqrt(2/sqrt(3))/(2 sqrt(2)),
E=c/sqrt(2). These follow from the exact angular attenuation
of the prior two-Poisson retained/rim and global spare proofs
using their L integrals <=1 and dropping 1+R² if favorable.
Thus write (M_h=Ah+(2/3)Ch^{3/2}+Eh²/2) for its low mass,
and (W_h=(2/5)Ah^{5/2}+Ch³/3+(2/7)Eh^{7/2})
for the low mass weighted by r^(3/2).

On two retained heights of minimum r' and maximum s',
(e^{-h_{xy}}J\le(r'/s')j(r'/s')), with
(j(v)=\min(1,\pi/[2(1+\sqrt{1-v²})])).
The existing complete balanced kept-pair upper of this charge,
independent of both other factors, is .15372523759298962
(use outward .15372523759298970). Also
(j(v)\le\pi/4+v²/\pi). Indeed as a function of v²
the uncapped expression is convex (positive binomial series),
and the secant between its value pi/4 at zero and value one
at π-π²/4 has slope 1/pi. After that point the capped function
is <=1, below the same secant.

## Five positive cover regions for the rigorous upper

Choose a small retained height eta<1/4 and angular main radius d.
First (region 1), omit exact transfers and charge any retained
height below eta using M_h times the kept-pair integral.
For the principal pi/4 ratio term integrate the attenuation
polynomial (a+bR^{1/4}+cR) at r'<=eta and at r'<=s'<=1/4,
then use one for larger s'. This is a finite sum of powers/logs,
all explicit in the replay. In particular for inner monomial
s'^beta with beta>0, integrating against r'^{alpha-1} gives
(eta^\alpha/\alpha[(S^\beta-\eta^\beta)/\beta+
\eta^\beta/(\alpha+\beta)]), S=1/4; for beta=0 use
(eta^\alpha[\log(S/\eta)+1/\alpha]/\alpha).
For the additional v²/pi term it suffices to discard both
M attenuations. Its paired radial charge before 1/pi is
((\eta²/2-\eta^4/4)/\sqrt2).
All pieces are positive and can be computed by directed arithmetic.

For the remaining regions both retained heights are >=eta.
The weighted kept charge needed with actual F_xF_y in two
angular regions can be integrated exactly after dropping attenuations
and J<=1:
[
 \int W_xW_y R_x^{-2}R_y^{-1}e^{-h_{xy}}J
 \le \frac1{\sqrt2}\left[\frac{3}{2\eta}-2+
                 \frac\eta2-\log(1/\eta)\right]=K_\eta^{(w)}.
]
This follows by splitting the order of x,y and using min/max
height for the distance. It is substantially sharper than using
eta^-3 times the full charge.

For region 2, |delta|=|theta_u-pi|<=d, use the original measures
and compare to the exact auxiliary B. Let
(b_h=\sqrt{1-h²},\ k=b_h(1-d²/12),\ c_0=[2(1+b_h(1-d²/2))]^{-1}).
Then on this sector
[
 P_0(u)\le c_0 r,\quad
 P_3(u)\le r/(r²+k\delta²),\quad
 P_5(u)\le r/[2(1-|\delta|)] .
]
These follow from elementary upper/lower sine and cosine
inequalities. Put a0=h/eta, z0=a0² and
(L=[(1-2z0)(1-2z0/(1-2z0)^2)]^{-1}).
The exact distance H=cosh h_xu obeys
(rH=D_\theta(x)+O_\mathrm{abs}(r²/R_x)), with constant 1,
where D_theta=cosh rho_x-sinh rho_x cos(theta-theta_x)>=R_x/2.
Then (e^{-h_{xu}}\le r P_\theta(x) L): use H>=
D_theta/r (1-2z0) and
(2/(1+\sqrt{1-H^{-2}})\le(1-H^{-2}/2)^{-1}).
Also (|\partial_\theta\log P_\theta(x)|\le1/R_x),
so product of the damping factors to u is bounded by
(r^{3/2}L^{3/2}P_3(x)P_3(y)^{1/2}
 e^{c'|\delta|}) with c'=3/(2eta).
Here n<=a0² by the height inequality, hence
(J\le(\pi/4)/(1-a0²)).
The retained integral of (e^{-h_{xy}}P_3(x)P_3(y)^{1/2})
against the original two sites is bounded by exact B.

It remains to integrate the explicit angular envelope, not
take its worst angular distortion. On t=|delta|<=d, bound the
convex (e^{c't}/(1-t)) by its chord (1+At),
(A=(e^{c'd}/(1-d)-1)/d). For the remaining Lorentz square
the integrals over the whole real line are
[
 \int\frac{r³,d\delta}{(r²+k\delta²)^2}=\frac\pi{2\sqrt k},
 \qquad \int\frac{r³|\delta|,d\delta}{(r²+k\delta²)^2}=r/k.
]
Exact positive integration in r leaves the main multiplier
(h\sqrt{c_0}/(2\sqrt{k})[1+Ah/(\pi\sqrt k)])
times the above physical prefactor, B, L^(3/2) and J ceiling.

For region 3, d<|delta|<=pi/3, use balanced spare profile.
The individual upper factors are (P_0\le a_0' r),
(P_3\le r/(k'\delta²)), (P_5\le a_5' r), with
(a_0'=[2(1+b_h/2)]^{-1}),
(a_5'=[2(1-\sqrt3/2)]^{-1}), (k'=b_h(1-\pi²/108)).
Multiply positive powers 5/4,5/4,1 and area r^-2 drdδ,
then integrate r^(3/2) and both tails |δ|^-5/2. This yields
((2/\pi)(a_0')^{5/4}(k')^{-5/4}a_5'
 (2h^{5/2}/5)(4d^{-3/2}/3)).
Multiply by the known full balanced kept-pair ceiling and
128 sqrt(pi). No conditional approximation enters.

Region 4, pi/3<|delta|<=pi/2, has (P_3/P_0\le3),
(P_0\le r/2), (P_3\le r). The angular integral of P5
on the complete circle is pi by its Poisson formula. Thus the
balanced spare mass here is <=2^(-1/4)r^(1/2)dr. The direct
transfer bound gives a positive charge
(128\sqrt\pi\, 2^{-1/4}(2\sqrt2)3^{3/4}
 K_\eta^{(w)} h³/3).

Region 5, the opposite hemisphere, has (P_3/P_0\le1).
Use the same transfer and weighted kept charge, but integrate
the spare against the full radial W_h. Its whole upper is
(128\sqrt\pi(2\sqrt2)K_\eta^{(w)}W_h).
The five regions form a disjoint cover up to null boundaries.

## Independent genuine lower for the same spare region

Keep both retained heights >=eta. The site nu in B is
the prior Y profile times (sqrt{P_0P_3}=R/(2\sqrt{1-b²\cos²\theta})\le1/2).
Thus its height density is at most 1/2. By the simple kept
height ratio, (B_\mathrm{kept}\ge B_\mathrm{lo}-
\eta²[\log(1/\eta)+1/2]/4).

For the spare use just |delta|<=d (d=1 in the lower replay).
Put (c_r=2/(1+b_h)). The original Poisson factors give
(P_0\ge r/4), (P_3\ge r/(c_r r²+\delta²)),
(P_5\ge r/[2(1+|\delta|)]).
From H<=D_theta/r(1+2z0), the dampings to u are now bounded
below by (r^{3/2}(1+2z0)^{-3/2}
 P_3(x)P_3(y)^{1/2}e^{-c'|\delta|}).
Also (J\ge J_0\ge(\pi/4)(1-z0/4)): use
(sqrt{1-mv²}\ge1-mv²), (m\le z0),
and the exact beta moment (int_0^1v²\sqrt{1-v²}dv=\pi/16).
The angular factor (e^{-c't}/(1+t)) lies above its tangent
(1-(c'+1)t). Use the unweighted whole Lorentz square integral
minus its tails beyond d, and upper-bound the first absolute
moment by its whole integral. Therefore the joint angular/r
factor is safely bounded below by
[
 \frac{h\pi}{2c_r^{3/2}}-\frac{h^4}{6d³}
   -\frac{(c'+1)h²}{2c_r}.
]
Multiply by (1/(2\pi)) from the normalized spare profile,
the physical prefactor, kept B lower and the finite damping/J
factors above. Maximizing over any finite list of eta choices
only improves the lower; this yields the printed values.

## Cold replay

Complete two-sided source:
ht_mixed_K5_finite_spare_two_sided_replay_20261221.cpp
SHA 29da7614bc1f06781d3590b97c85275e42ba03dd01dc54ba7104a53c02326bd0.
Compile g++ -O3 -std=c++17 -fno-fast-math and run with no arguments.
At h=.001: lower printed .00056232347722444561 (eta=.018),
upper .00090979585859411283 (eta=.030,d=.045). Five pieces
printed .00011077924659211769, .00065135065629638538,
.00004179860209353513, .000012903855239152342, .00009296349837291653.
The two grid searches choose among separately justified finite
bounds; no interpolation, true-optimum claim, or optimizer trust.
The exp and log enclosures use positive geometric-tail bounds
on their elementary power series and outward binary64 arithmetic.
