# Transverse Gaussian concentration: a nonzero logarithmic width correction

**Physical parity correction.** In the even-block attached graph, the direct exterior chord `r0` is **D**, not N; both exterior ear legs are N. This supplies the shared-vertex switch sign and multiplies the two surviving singleton faces by the same sign. The magnitudes and the oriented Gram/tomography formulas are unchanged. The local detached one-block coarea calculations themselves do not use an exterior label.

Use the native active K4 block with singly reflected 01, source (-1,1,0,0), and fixed articulation real slice x0=0. An inverse-width vector b refers to the norm in the leading small shared-width coarea, not to the marker width itself. Write E_unmarked for its signed original unmarked detached coefficient, of magnitude 1/9. Then for a transverse small *passive* inverse width η,
\[
 T_E(1,\eta,0)=\frac{15}{32}E_\mathrm{unmarked}
   +c_\mathrm{pass}\,\eta^2\log(1/\eta)
   +o(\eta^2\log(1/\eta)),
\]
where c_pass has the strict sign of E_unmarked, and
\[
 \frac9{8192\pi}\le |c_\mathrm{pass}|\le\frac14.
\]
For the passive-symmetric inverse vector (1,η,η), the coefficient is exactly 2c_pass. In particular the two-physical-label ensemble (α,β)=(+1,+1) and (−1,−1) at common γ has a nonzero transverse logarithmic coefficient under a symmetric pair of nonconstant passive Gaussian profiles. The individual named physical response is still not decided.

## Fixed-ray concentration and exact coefficient

Let (a,b,c,d,e,f) be conductances in the usual order. Delete the reflected a. Write B=b+d, D=c+e, fix B+D=1, and put J=BD+f. Let C be the effective terminal conductance of the deleted network and (0,u,v,w) the ordinary source voltages with a restored. Let p=v/u,q=w/u be dimensionless interpolation coefficients. The two passive real variables are ξ+(p,q)s at x0=0,x1=s, where ξ is the centered passive Gaussian of covariance Σ=(1/2)[[B+f,-f],[-f,D+f]]^(-1), independent of s. The normalized real endpoint Gaussian is from exp(−(a+C)s²). The original real determinant's two linear factors depend only on ξ, with rows l=(w,−v) and m=(w−u,u−v), because their conditional endpoint means vanish. Write σ=Σ_22 in vertex notation (the variance of ξ2).

For k≥0 set Q(k)=∫e^(−r²)[sqrt(r²+k²)−|r|]dr over ℝ. Splitting at |r|=k and |r|=1 gives Q(k)=k² log(1/k)+O(k²) as k↓0, and |Q(k)|≤C_* k²[1+log_+(1/k)] globally: in the middle range replace the difference by k²/(2|r|) with error O(k⁴/|r|³), and the other ranges are O(k²). After replacing the measured passive coordinate ξ2+p s by ξ2, scaling r=s√(a+C) gives the s integral as Q(η√(a+C)|ξ2|)/(a+C). Its coefficient of η²log(1/η) is exactly ξ2². The half-projective real conversion gives 2, and the unmarked full endpoint Gaussian integral was π/(2√(aC)). Thus the local coefficient relative to the fixed-ray unmarked Wick contraction is
\[
 \frac{4\sqrt{aC}}\pi
 \left[\sigma+\frac{2(l^T\Sigma e_2)(m^T\Sigma e_2)}{l^T\Sigma m}\right].
\]
Here e2 is the internal coordinate vector for site 2. The normalized reflected-edge unmarked density is 3(1−t)^2dt for t=a/(a+C). Since sqrt(aC)=C sqrt(t/(1−t)), its average factor is (12/π)C Beta(3/2,5/2)=3C/4. The bracket's dependence on u cancels. The exact convergent expression is therefore
\[
 c_\mathrm{pass}=\frac34 E_\mathrm{unmarked}\,\mathbf E_\nu
 \left[C\left(\sigma+2\frac{(l^T\Sigma e_2)(m^T\Sigma e_2)}{l^T\Sigma m}\right)\right],
\]
where ν is the positive normalized deleted conductance law of the exact unmarked E coefficient.

## Absolute domination of the logarithmic extraction

For real s≠0, the derivative in U of sqrt(s²+η²U²)−|s| is bounded by η²|U|/|s|. Replacing U=ξ2+p s by ξ2 therefore costs O(η²)(|ξ2|+|s|) with p∈[0,1], up to fixed constants. Relative to the full endpoint normalization, the |s| error multiplies the raw absolute block integral by O(sqrt(aC)/(a+C)), bounded uniformly; its absolute integrability is already established. The |ξ2| error multiplier is O(sqrt(Cσ)) after integrating s and taking an internal Gaussian absolute moment. A finite such bound follows below. For simultaneous symmetric passive widths the same reasoning applies with the Euclidean norm on the two residual coordinates and p replaced by the two-vector (p,q).

Put X=x(1−x), Y=y(1−y), m0=Bx+Dy, M=m0(1−m0), and C0=BX+DY in deleted-law variables (b,d)=B(x,1−x), (c,e)=D(y,1−y). The positive normalized f-integrated ν density is
\[
 \pi^{-1}\frac{BD\sqrt{XY}}{C_0 M^{3/2}}.
\]
Direct Schur formulas give C=(BD C0+fM)/(BD+f), so C0≤C≤M, and 1/2≤σ≤1/(2B). Also the absolute Gaussian Wick moments of degree two in (l·ξ),(m·ξ), with one/two powers or normalized log of ξ2, are bounded by a universal constant times their Cauchy-Schwarz scale sqrt(Var(l·ξ)Var(m·ξ)) times the appropriate power of sqrt σ. Dividing by |lᵀΣm| gives a bound sqrt(M)/C: the ratio is sqrt[(b+c−C)(d+e−C)]/C ≤sqrt(M)/C, by the active Kirchhoff identities for the four terminal conductances. This is an absolute bound; the signed Wick ratio is used only after establishing DCT.

For the |ξ2| change error, multiplication by sqrt(Cσ) followed by f integration is bounded by a constant times sqrt(B)D sqrt(XY)/C0^(5/2), since M≥C0. With C0≥2 sqrt(BDXY) this is locally integrable, bounded by a constant times B^(-3/4)D^(-1/4)X^(-3/4)Y^(-3/4). The main log extraction, after factoring sqrt(aC) and the internal ξ2² scale, is bounded using Cσ times the absolute relative Wick factor sqrt(M)/C. After f integration this is dominated by sqrt X/(sqrt Y M). Since M≥C0≥(BX)^(3/4)(DY)^(1/4) times a positive constant, it is bounded by a constant times B^(-3/4)D^(-1/4)X^(-1/4)Y^(-3/4). The only additional logarithm from Q is bounded by 1+log_+(1/(sqrt(a+C)sqrtσ))+|log|Z|| for the standardized Gaussian coordinate Z. The last has finite Gaussian weighted moments, and (a+C)σ≥BX/2 gives integrable logs in B and X. These bounds justify a joint dominated limit. The symmetric two-coordinate weight gives the sum ξ2²+ξ3² in the coefficient, since each term in the log bound can use its own standardized coordinate and positivity of the Euclidean norm; exchange symmetry makes the two coefficients equal.

## Strict signed quantitative enclosure

Kirchhoff gives lᵀΣe2=ue/(2J)>0, mᵀΣe2=−uc/(2J)<0, and lᵀΣm=−u(cw+bv)/(2J)<0. Moreover uw's harmonic equation (D+f)w=fv+ue bounds the covariance quotient by σ. Thus the bracket lies between σ and 3σ. Globally Eν[Cσ]≤1, since the f-integrated upper density for Cσ is at most (2π)^(-1) B^(-1/2)Y^(-1/2). On B,x,y∈[1/4,3/4] the ν density is at least 9/(8π); that box has volume 1/8; and Cσ≥3/32 there. Substitution into the exact coefficient, using |E_unmarked|=1/9, gives the stated two explicit bounds. No numerical integration or positivity claim for the original signed mixed term is used.


The exact polynomial and normalization checker was independently replayed.
