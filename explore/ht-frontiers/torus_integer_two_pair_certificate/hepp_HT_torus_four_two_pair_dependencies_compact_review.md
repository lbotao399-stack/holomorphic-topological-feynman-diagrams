# Exact matched, distinct/equal, and equal/opposite two-pair cases

Public input formulas and physical dependencies:
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_equal_norm_shell_covector_two_jet_criterion.md`: equal-norm even/odd coefficient identities.
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md` and `explore/ht-frontiers/torus_resonant_unique_dependency_proofs.md`: actual E and O repeated-face formulas, not distinct limits.
- `explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_general_two_pair_criterion_and_bounded_exact_scan.md`: signed distinct S2 and S3 formulas and phase normalization.
- `explore/torus/modewise-massless-Laplace-and-massive-Poisson-test.md`: exact branch comparison/signed normalization. The fixed strict remaining reciprocal gap is the same hypothesis as the already-public action theorems.

## 1. Equal-norm swapped signatures

Write projection rows $(n,j)$ and $(\epsilon j,\delta n)$ for the two shortest directions k,l, at common length, and suppose the swapped absolute labels are genuinely distinct. The two directions form a unimodular reciprocal basis. If one label is zero, or if $\epsilon\delta=1$, orient l to give the actual swap $(j,n)$. Equal-norm source exchange is the orthogonal reflection R fixing a+b and negating a−b; the projected labels show Rk=l. Thus R is an integral reciprocal-lattice symmetry. Source exchange preserves the full kernel and d is linear, so the odd covector part $d\parallel a-b$ gives exactly zero full contrast; the Abel regularization and real lateral construction respect R.

If $\epsilon\delta=-1$ and both labels are nonzero, the difference of squared source norms is proportional to $t(\epsilon-\delta)nj$ (t is the signed mutual cosine), forcing t=0. The reciprocal lattice is square and a,b are orthogonal with equal norms. A quarter-turn exchanges the two squared source projections in the kernel denominator. Its average of $(d\cdot w)((a+b)\cdot w)$ is $|w|^2 d\cdot(a+b)/2$, so the odd covector again cancels exactly, in lattice and comparison. This is the quarter-turn branch, not an assertion that its source exchange itself preserves the lattice.

For the even component $d=\kappa(a+b)$, let $(p,S)$ be the projections of a+b in a normalized-length retained frame and $P=|a+b|^2$. For distinct absolute labels, the public exact even determinant identity reads

$$
S_3-\frac{15}{8}S_2=\frac{2\kappa P}{27}
(13+18p^2/S^2+9p^4/S^4).
$$

Its two matching brackets have positive sum. At one zero label Replay A checks the same even identity directly using the true face formulas (normalize to (1,A),(0,B), $B^2=1+A^2$). In the quarter-turn branch the two even S2 terms instead sum exactly to $-(2\kappa/27)(13P+3\sum p_i^4/S_i^2)$, nonzero. Thus the even component preserves geometric action by S3, actually S2 in the quarter-turn branch. Both sources individually matched is a different primitive stratum below.

## 2. D/E exact third-jet closure

Orient E with labels (N,N), N>0, and D with (p,q), P=p+q>0, Q=p−q≠0. Put r=P/N and $h=\sqrt{1-t^2}$, $|t|<1/2$. E is the only S1 contributor. Its tune makes the covector direction proportional to $((3S/2),1)$ with $S=(P-2Nt)/(Nh)$; the common nonzero real factor may be removed. The complete S2 tune is

$$
F=104rt^2-(39r^2+36)t-8r=0.
$$

Convexity and $F(0),F(1/2)<0$ force t<0 and algebraic. The repeated E S3 has its only K² coefficient proportional to $G=5(P-2Nt)^2-2Q^2+4N^2(1-t^2)$ and to $NS\ne0$; the distinct D S3 is marker-independent. If G≠0, transcendence of π gives nonzero S3 since the *direction*, after scaling, is algebraic. If G=0, the exact signed row in Replay B reduces to $T=1560rt^2-(585r^2+796)t+8r$, and $T-15F=128r-256t>0$. Thus D/E survives geometrically by S3 even for a real covector and real initial t.

## 3. General E/O and the primitive individually matched case

Orient E as k with projections (N,N) and O as l with (M,−M), N,M>0. Use $h=\sqrt{1-t^2}$ and covector $(D,E)$ in the k frame. The exact E S1 zero line is $D=-3tE/h$. On that line the E S2 is $80NtE/(9h)$; the genuine O S2 is $-128NtE/(9h)$, so total $-16NtE/(3h)$. The exact determinant of S1/S2 is $64N^2t/(27h)$, tested by Replay C with the frame rotation signs. Thus t≠0 survives by S1 or S2; at t=0, S1 detects D, and when D=0 the integral transverse reflection exchanges $(N,M),(N,-M)$ and flips d, making the full contrast identically zero.

If both source signatures are *individually* matched, each source lies on one of the two angle bisectors of k,l. These are orthogonal; independence requires different bisectors. In the integral reciprocal basis primitive columns are $(1,1),(1,-1)$ up to signs and swaps (nonzero multiple would not be primitive), so index is exactly two and the channels are E/O. The preceding paragraph therefore suffices. Replay D also verifies this case independently through the vector reflection in a: writing transverse AB=−1, on E S1 tuning the exact S2 sum is $8SE/3$ with $S=A+B$, so the only equal-norm full-zero option is the same reflected square.

The action transfer for all nonzero finite jets is the previously fixed-geometry matching of the scalar contrast, and all symmetry nulls here are exact identity, not a bound on many vanishing jets.

## Replay A: swapped equal-norm test


[Standalone exact replay](verify_swapped_equal_norm_two_pair.py).

## Replay B: signed D/E reduction

[Standalone exact replay](verify_mixed_distinct_equal_two_pair.py).

## Replay C: E/O mixed-frame determinant

[Standalone exact replay](verify_equal_opposite_two_pair.py).

## Replay D: orthogonal individual-matching cross-check

[Standalone exact replay](verify_orthogonal_matched_two_pair.py).
