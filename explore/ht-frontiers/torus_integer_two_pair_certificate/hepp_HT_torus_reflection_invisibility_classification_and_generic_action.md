# Exact reflection-invisibility classification and the generic first unmatched action

Work with the explicitly paired scalar torus kernel in hepp_HT_torus_general_primitive_sources_exact_action_gap.md. The two independent integer sources a,b are primitive, d is any nonzero covector, and \(\rho>0\). This note classifies the exact pointwise oddness mechanism under real orthogonal reflection. It also determines the first nonzero Poisson action on the corresponding reflection-odd family away from a locally finite set of tied aspect ratios. It does not classify accidental Fourier cancellations outside that mechanism.

## Pointwise classification

A reflection R in the orthonormal spatial frame satisfies \(f_{m,\rho}(Rw)=-f_{m,\rho}(w)\) identically if and only if the following hold:
1. It exchanges the two source lines, with \(Ra'=s b', Rb'=s a'\) for \(s=\pm1\); in particular the two source norms coincide.
2. \(R d'=-s d'\). Equivalently \(d\cdot a=-d\cdot b\) for either s.

The proof is algebraic, for any one positive integer m. The four translated denominator quadrics \(|w\pm\rho i'|^2+m^2\) are distinct irreducibles over the real polynomial ring (they are strictly positive everywhere real). None cancels. Indeed the numerator is a nonzero linear form \(d'\cdot w\) times a cubic with highest term \(|w|^2(a'+b')\cdot w\) and only a lower linear term. If a translated quadratic divided the cubic, the quotient would have highest linear term \((a'+b')\cdot w\); the zero quadratic term in the cubic would then require \(c|w|^2\pm 2\rho(i'\cdot w)((a'+b')\cdot w)\equiv0\), which first gives \(c=0\) by testing \(w\perp i'\), then is impossible. Thus R preserves the four shifted poles as a set, since it preserves the centered poles themselves. If it preserves both unoriented source lines, these lines are its two orthogonal axes; on each axis the exact numerator reduces to a nonzero scalar polynomial times the respective component of \(d'\), so oddness forces both components zero (on the anti-fixed axis also use \(f(-w)=f(w)\)). If R exchanges the lines it has a common exchange sign s by \(R^2=1\). Equal norms factor the numerator as \((d'\cdot w)((a'+b')\cdot w)\) times a radial factor, and \((a'+b')\) has eigenvalue s; oddness is exactly the second stated condition. The two reflections differ by inversion, under which the kernel is even, so they impose the same covector pairing condition.

For clarity the coordinate-free implication in item 2 must be read as \(d\cdot a=-d\cdot b\) for **either** sign s: \((Rd')\cdot(Ra')=(-s d')\cdot(s b')=-d'\cdot b'\). In particular the original pairing (0,−1) prohibits this mechanism at any source index. This does not prohibit a different, integrated, accidental mechanism.

## Reflection arithmetic and exact matched-mode cancellation

Let \(D=\det(a,b)\), \(g_\pm=\gcd\) of the two components of \(a\pm b\) taken positive, and let \(J(u_x,u_y)=(-u_y,u_x)\). The positive exchange reflection on direct lattice coordinates is
\[
T=I+(a-b)(J(a+b))^{\mathsf T}/D .
\]
For an equal-norm Gram it is orthogonal in that Gram. Its dual is \(T^{-\mathsf T}=T^{\mathsf T}\); define the matchable sublattice
\[
\mathcal M=\{k\in\mathbb Z^2:T^{\mathsf T}k\in\mathbb Z^2\}.
\]
Factoring the primitive difference and primitive quarter-turn of the sum, this is precisely the congruence
\[
((a-b)/g_-)\cdot k\equiv0\pmod m,\qquad
m=|D|/\gcd(|D|,g_+g_-).
\]
Its index is m because the covector in the congruence is primitive. In particular T preserves the whole lattice iff \(|D|\mid g_+g_-\). The index of the primitive direct eigenvector basis is \(h=2|D|/(g_+g_-)\), a positive integer, and \(m=h/\gcd(h,2)\). Thus lattice symmetry occurs exactly at eigenbasis index 1 or 2. A unimodular source basis always satisfies it; then any such reflection-odd kernel has identically vanishing whole amplitude and real reconstruction, not a nontrivial finite-action gap. The original no-gap theorem independently transports to any unimodular sources with the original pairings by the change of integral source basis.

Every matchable mode is canceled exactly by the reflected mode of the same length, on the physical Fourier side and on the branchwise massless/Laplace side. Modes on the two eigenlines vanish individually (Fourier inversion and reflection oddness); the corresponding reciprocal labels annihilate \(a-b\) or \(a+b\). Each perpendicular family also belongs to the matchable sublattice: \(T^{\mathsf T}J a=-J b\) and vice versa. Primitivity of the sources is needed here to conclude this for **every** reciprocal vector on those lines, not only integral multiples of a nonprimitive label. Consequently an unmatched k has integer projections \(n=a\cdot k,j=b\cdot k\) with \(nj(n^2-j^2)\ne0\). Its reflected partner is absent, so this exact geometric pairing does not cancel it.

The positive-real Borel perpendicular branches cancel pairwise under reflection including multiplicities, regardless of whether the whole lattice is preserved. The branchwise matching and angular Abel argument of hepp_HT_torus_negative_hex_equal_norm_uniform_massless_subtraction.md therefore apply here: the real average equals the positive-ray continuation, and the exact real massive contrast is a sum over unmatched modes only after the reflected-mode cancellations.

## Generic action and exact individual unmatched coefficient

Set \(d\cdot a=-g,d\cdot b=g\) (g cannot be zero since d is nonzero). In each normalized reciprocal frame write the two sources \((n,A),(j,B)\) and transformed covector \((d_x,d_y)\). Let the reference covector \(d_A\) have pairings (0,−1) and \(d_B\) the source-swapped pairings (−1,0). Then \(d=g(d_B-d_A)\). The distinct integer phase selection gives vanishing of the first prefactor for every unmatched mode, and the exact second polynomial simplifies by linearity and source exchange to
\[
S_2=-\frac{104}{27}\,d_x(n+j)\ne0 .
\]
Indeed if P is the displayed distinct-label second numerator, the exact identity
\(P(n,j,A,B)+P(j,n,B,A)=52(A+B)(j-n)^2(j+n)\)
holds modulo the equal-source-norm relation \(A^2-B^2+n^2-j^2=0\). Combining the two signed denominator transforms and using \(d_x=g(A+B)/(Aj-Bn)\) gives the formula. The factors \(d_x,n+j\) cannot vanish on an unmatched mode because those zeros correspond precisely to one of the reciprocal eigenlines. This explains the strict positive coefficient in the example note without requiring a separate special shell calculation.

Fix a,b,d in the odd family and vary the positive relative squared length along the two reflection eigenaxes. If m>1 there are unmatched vectors. Outside a locally finite set of aspect ratios the minimal unmatched reciprocal shell is a unique pair. To see this, a length equality for two fixed unmatched pairs is linear in the positive aspect weight; it cannot hold identically, since equal absolute projections on both reflection axes mean the pairs are equal or reflections of each other, and the reflected unmatched vector is not in the lattice. On compact aspect intervals only finitely many vectors can be minimal unmatched by uniform ellipticity and a fixed test unmatched vector. For each aspect not in this finite local exception set, the exact first physical action is \(2\pi\lambda_{\mathrm{unmatched}}\), the prefactor is \(\rho^{5/2}\pi S_2/(4\sqrt{\lambda_{\mathrm{unmatched}}})\), and the remaining shell and circle modes have strict Poisson gap by the exact contour estimate. **There may be a genuine fixed-shape gap if shorter matchable modes exist.** In particular choose anisotropy making a primitive reciprocal eigenline vector uniquely shortest, then generic nearby aspects exhibit a strict gap whenever m>1. Such a choice is always possible: the eigenline is rational, and the transverse projections of lattice vectors off it have a nonzero discrete minimum so the other eigenweight may be increased enough. This does not settle possible further signed total cancellations at the locally finite tied unmatched aspect ratios.

## Exact finite replay

Standalone [exact replay](hepp_HT_torus_reflection_invisibility_classification_and_generic_action_replay.py).