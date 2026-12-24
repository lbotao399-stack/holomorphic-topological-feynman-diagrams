# Exact common-X matching on a bounded negative-double-scale overlap

Fix the actual negative family T=−iε, a=i, b=−(1+ε)(1+i)/2 and use the corrected normalized stars. Write X=x+z, t=(z−x)/X, v=(y−y0)/X, y0=ε/(1+ε), and R=X/ε. Work with a smooth angular test χ(t,v), bounded v support, on the physical t strip, and a smooth radial cutoff κ(R) supported sufficiently near R=0 and equal to one there. The fixed upper bound R0 can depend on the bounded angular support, but not ε. In particular y=ε(s0+Rv)>0 throughout the retained bounded-v chart. No comparison of its omitted angular complement or outer R tail is made.

## Leading counterterms from the physical Euler source

Use the actual Euler order-three polynomial P3(A,B,C) after its exp(−9iπ/4) phase is stripped; all nominal order-two terms cancel identically. Put A=R(1−t)/2, B=1+Rv, C=R(1+t)/2. Write P3=R^6[A6+R A7+R² A8+O(R³)]. The symbolic replay verifies the Gaussian coefficient tables below, with each row's polynomial multiplied by (t+1)(t+i)^(10−k)/Dk:

| k | Dk | polynomial |
|---|---|---|
| 6 | 90090 | (−19−7i)t+7+19i |
| 7 | 180180 | (101−67i)t³+(−228−84i)t²v+(−105+119i)t²+168tv+(−113+39i)t+(−228+84i)v+93−95i |
| 8 | 180180 | (25+178i)t⁵+(505−335i)t⁴v+(−239−126i)t⁴+(−570−210i)t³v²+(−190+1100i)t³v+(−28−408i)t³+(630−570i)t²v²+(−1160−330i)t²v+(408+200i)t²+(−570+630i)tv²+(270−1040i)tv+(3+230i)t+(−210−570i)v²+(475+465i)v−169−74i |

Set B0=−(t+i)/2, D0=t/2+i(v−1/2), Q0=−(t+i)v/2+i(1−t²)/4, and p=11/2. The leading overlap distributions γ0,γ1,γ2 are exp(−9iπ/4) B0^−p D0^−p /2 times, respectively,

A6,
C7=A7−p(Q0/B0)A6,
C8=A8−p(Q0/B0)A7+[p(p+1)/2](Q0/B0)^2 A6.

D0 here is the principal angular finite part; B0 and its small R perturbation are regular off cut. In particular C8=−95/576576−191i/2882880 at (t,v)=(0,0), where neither star is zero or on its cut. Thus γ2 has genuinely nonzero tests. In contrast C8 vanishes at (t,v)=(1,0), consistently with the higher ε^4 rate of that particular fixed-detuning logarithmic anchor.

## Uniform comparison with the fixed-detuning radial jets

Write the exact fixed-detuning physical density as X^−3 Gε(X,t,v) dX dt dv, including the full angular normalization. Let G_{j,ε} be the coefficient of X^j in its distribution-valued Taylor expansion at X=0 (at fixed ε). With X=εR the exact density is ε^−2 R^−3 Gε(εR,t,v). The key uniform convergence is

ε^−5 Gε(εR,t,v) = H0(R,t,v)+O(ε)

in each fixed C_R^k angular distribution seminorm on the bounded overlap, where H0 has Taylor coefficients γ0,γ1,γ2. To check this without appealing to fixed-ε uniformity, use exact Bε=U/(ε²R) and Dε=V/(εR), and choose R0 small enough that the first stays uniformly off cut on bounded v. The other is a smooth uniformly transverse angular pole, with a transverse ordinary cut crossing at an angular t boundary; the canonical pullback and ordinary moving cut give smooth families on this interval. The exact signed source at fixed ε is identically divisible by R^6 after the coordinate substitution because every compact row has i+k+p+q≥6. Its Euler expansion is uniform on a larger compact R chart and has no ε² term in the density; thus dividing by R^6 is uniform by Taylor extraction in R, with fixed seminorms. The order-three source is the above P3; replacing the exact scaled B Cartesian coordinate s0+Rv by 1+Rv does not differentiate a surviving lower-order term, as the lower-order polynomial vanishes identically. Every first omitted physical branch has at least one further ε power. These observations give the stated comparison after including positive Jacobian and star scales.

Consequently ε^(j−5) G_{j,ε}=γj+O(ε) for j=0,1,2 as distributions. No appeal to all-v finite coefficient is made.

## Conversion of the radial finite-part convention

Apply the same fixed-X subtraction prescription to the full density with the test χ(t,v)κ(R). If δ is the physical lower cutoff in X, the scaled lower cutoff is δ/ε in R. The two power divergences transform homogeneously. The logarithmic divergence contributes +⟨G_{2,ε},χ⟩ log ε after subtracting the original −⟨G_{2,ε},χ⟩ logδ. The bounded-overlap physical finite part is therefore

ε³ [ FP_R ∫ R^−3 ⟨H0(R),χ⟩ κ(R)dR + log ε · ⟨γ2,χ⟩ ] + O(ε⁴(1+|log ε|)).

Here FP_R subtracts the corresponding γ coefficients using the same homogeneous cut convention in R, and the error follows from continuity of that radial finite-part functional on a compact C^k seminorm (Taylor through degree two with third-order remainder). There is no O(1) finite term at this particular overlap, but a genuinely nonzero suppressed ε³ log ε scaling correction is possible. This logarithmic conversion is fixed by the common radial convention, not evidence for a universal full-cube correction. The t=1 anchor alone would miss it.

Replay with `python check_negative_double_scale_common_X.py source_cache.pkl` on the validated compact source cache. It re-derives the complete physical order-three polynomial and asserts all three counterterm polynomials and the nonzero witness.