# Named rank-seven physical assignment with a strict finite-width certificate

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


Use the simple rank-seven glued topology of [the odd-ear gluing proof](DETACHED_ODD_EAR_MARK_GLUING.md). The first K4 has edge order (01,02,03,12,13,23), passive ear directed (04,41), and reference hol source (−1,+1,0,0,0). The second K4 has edge order (45,46,47,56,57,67) with local reference source at 4,5; append high edge r0. The following **single** set of physical edge labels has a nonzero full inward lower-chain amplitude:

    odd core K4:  (D,D,N,D,D,N),
    odd ear:     (D,N),
    even K4:     (D,D,N,D,D,N),
    high edge:   N.

Its normalized localized magnitude is strictly greater than 1/504. In particular the cited width modulus proves its actual full inward lower chain nonzero at every 0<δ/A≤10^-330. This is not an exact evaluation of that label's magnitude and is unrelated to the still unresolved single-assignment sign switch of the earlier rank-nine topology.

## The ear image is label-selected exactly

In the direct-tree image representative use edge 04 direct and let σ=±1 be the image sign on 41. In the native real convention the two ear heat differentials are the negatives of d q1,d q2 for

    q1=(x4−x0)/sqrt(t04), q2=(σ x1−x4)/sqrt(t41).

The minus signs cancel in their product for both σ. Apply the exact rotation of DETACHED_ODD_EAR_MARK_GLUING.md with x1 replaced by σ x1 in the two real transformed arguments. The marked integration gives, in both cases, the same strictly positive endpoint factor exp(−x0²/t04−x1²/t41), with the same orientation: the coefficient of the integrated normal y in x4 stays +sqrt(sα(1−α)), independent of σ. The ordinary hol path and hol Gram are unchanged by the real image sign. Thus the two ear representatives are equal for each fixed signed core and the Walsh sum over chord 41 supplies factor 1+χ41. The chosen label N doubles the marked integral, rather than canceling it.

## Core orbits and the mixed-reflection determinant

Let J_ij be the native odd marked period with only core edge ij reflected and the ear in the preceding direct representative. After ear integration the core is loaded by diagonal real precision additions p0=1/t04>0 and p1=1/t41>0 at endpoints 0,1. The positive angular/time measures are symmetric under simultaneously exchanging old terminals 0,1 and the ear segment times; the extra hol scalar u is the positive ordinary terminal voltage drop at the fixed reference source and invariant under that relabeling. Thus the earlier native core permutation identities apply to these loaded integrals: passive 2↔3 gives J_02=J_03 and kills lone reflected23 and the tree-gauge all-negative core. Active 0↔1 in the core gives J_12=−J_02 (source sign reversal of the **core cubic**, with positive ear scalar treated separately), and then J_13=−J_02. The all-direct or any balanced core has identically zero core top form: its signed translation annihilates all real edge rows and the core hol rows. This remains true after multiplying by the extra endpoint Gaussian, even if the ear signs make the surrounding larger signed graph unbalanced.

For lone reflected 01 the core Wick sign stays strictly positive in the head-minus-image-tail determinant chart by the conditional-endpoint argument (the ear Gaussian changes only the endpoint mass). For lone reflected 02 compute in the same chart. Use a,b,c,d,e,f for the core conductances, V=(0,u,v,w) for the ordinary voltages including the extra ear path, with 0<v,w<u. The old determinant is

    2v (u x0−u x3−w x0+w x1)
       (−u x2+u x3+v x1−v x3−w x1+w x2).

Contract its quadratic part against the adjugate of the loaded signed real precision P+diag(p0,p1,0,0). Using exactly the passive equations d(u−v)=b v+f(v−w) and e(u−w)=c w−f(v−w), the result is

    −8 b² v²(a u+c w)
    −2 b u v(a u+b v+c w)(p0+p1)
    −2 b u² v p0 p1,

strictly negative. This exact polynomial identity is independently replayed. Gaussian determinant denominators and the remaining ear factors are positive. Relative to the native chart both single reflections introduce the same conversion sign, so J_02 and J_01 indeed have opposite strict signs, before any numerical integration.

Switching into direct core tree gauge introduces the same orientation signs as the isolated K4 core: − for the lone01 representative, + for lone02, − for lone03, and + for the direct-tree chords. This can be done on the reduced core real coordinates, since their endpoint Gaussian depends only on squares and the ear image result is independent of σ. Put E=−J_01 and M=J_02; they then have the same strict sign. In particular |E|=1/84 by [the exact marked period](DETACHED_ODD_EAR_EXACT_PERIOD.md). The graph's chosen core chord labels (α,β,γ)=(-1,-1,+1) therefore give K_core=E+2M in exactly the same Walsh stencil as the reference core. Including the independent ear factor two, the odd physical marked magnitude is 2|E+2M|>1/42.

## Complete physical rank-seven period

All eight integrated-vertex parity constraints product incident χ=(-1)^(1+outdegree) for even profiles hold for the explicit full label vector. In particular the odd ear's labels (D,N) implement the required odd marked-block parity once the even K4 is glued at site 4. The high tree edge is direct in the gauge and does not introduce a separate image sign. The complete image transform under localization separates the odd marked physical block and the even unmarked physical block by the two-block sign rule. The alternate product, odd unmarked times even singly marked, is identically zero by spatial sign parity. The even named block has normalized localized magnitude 1/6, so the complete named localized value has magnitude > (1/2)(1/42)(1/6)=1/504. Only the full low set survives the near-zero tent localization for this topology by the previous rank-seven affine exhaustion argument; there is no dropped signed subset. For δ/A≤10^-330 the previous E=15 norm bound gives error <10^-6, below this certified localized margin. No equality at finite width and no identification with a renormalized contact term are implied.

The exact checker check_odd_ear_named_physical_winner.py verifies the mixed Wick polynomial after passive substitution, every full graph parity constraint, and the arithmetic comparison. Together with the previous odd-ear and exact normalization replays this supplies a fully reproducible strict nonzero certificate for the named label.

[Exact loaded-Wick and full parity replay](check_odd_ear_named_physical_winner.py).
