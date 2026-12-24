# A named rigorously nonzero physical boundary assignment

Use [the full lower-chain Walsh construction](DETACHED_K4_WALSH_FULL_LOWER_CHAIN.md), with edges (01,02,03,12,13,23,r0), A>0 and source (−1,+1,0,0) on the detached sites. The explicit winning choice is

    (α,β,γ)=(-1,-1,+1),
    χ=(D,D,N,D,D,N,N).

With the four even tents supported near zero, this assignment has a **nonzero complete inward lower chain for every sufficiently small positive width**. No specific width is claimed. Both unbalanced contribution types appearing below have the same strict sign in this combination.

## Exact seven-channel classification at the chosen source

Use native order tail minus signed head. Let J_ij be the K4 grouped prefix with only edge ij reflected, before any tree-gauge switch. Let E=I_{--+} and M=I_{-+-} denote tree-gauge coefficients (subscripts are chord signs 12,13,23). The high root edge contributes one common nonzero factor to all unbalanced K4 periods: all four endpoints are forced to zero, so it is immaterial to the low proof which low site is incident to this root edge. The compatible four even tents all evaluate to one on these charts.

For any vertex transposition the induced permutation of the six unoriented K4 edges is even. Its sign on the hol vertex and real vertex variables cancels between directions. Each edge reversal contributes its image sign σ_e, since the hol directed factor changes sign and the native real directed factor changes by −σ_e. This gives the permutation rules directly. They have also been checked by exact substitution in the Wick determinant for arbitrary symbolic time conductances and voltages, in check_detached_k4_named_winning_labels.py. The denominator and projective positive heat measures are invariant under those permutations. Source sign reversal negates the amplitude because the supported hol wedge has three current rows, each linear in the source.

* Swapping passive vertices 2 and 3 preserves the source and sends lone 02 to lone 03, with reversed edge 23 direct. Thus J_02=J_03. It kills lone 23, where the reversed edge is reflected. It also kills the tree-gauge channel ---: that channel is fixed by swapping 2 and 3, while its edge 23 is reflected.
* Swapping active vertices 0 and 1 interchanges lone 02 and lone 12 and reverses only the direct edge 01. It negates the source, yielding J_12=−J_02. Passive swap then gives J_13=−J_02.
* Tree-gauge switching in the unweighted native real wedge at site i contributes (−1)^(1+outdeg(i)) when its sign is switched, including the real spatial orientation. Outdegrees at 0,1,2,3 are 3,2,1,0 in the original orientation. Thus the tree switches in lone 01,02,03 give signs −,+,− respectively, and the two lone chord representatives need no switch. Here E=−J_01 and M=J_02.

Consequently the exact table at this fixed source is
```
s12,s13,s23      contribution
+,+,+             0 in the localized limit (balanced real translation)
-,-,+             E
-,+,-             M
+,-,-            -M
-,+,+            -M
+,-,+            -M
+,+,-             0 by passive swap
-,-,-             0 by passive swap
```

## Strict same-sign E and M without numerical integration

The single-reflected 01 representative has a fixed nonzero determinant sign by [the fixed-channel determinant theorem](DETACHED_UNBALANCED_K4_POSITIVE_PREFIX.md). Map 02 to 01 by swapping vertices 1 and 2: the reversed edge 12 is direct, so no extra sign. In the reflected-01 determinant formula the injection now lies at vertex 2 while the vertex 1 of that formula is passive. With potentials (0,u,v,w) all of u,v,w are positive, and passivity at vertex 1 gives the exact identity

    d(u−v)+e(u−w) = −a u.

Thus 8 a u (b v+c w)[d(u−v)+e(u−w)] is strictly negative on the entire projective conductance domain, whereas the same determinant for lone 01 at the original source is strictly positive. The native-versus-head-tail change multiplies both one-reflection representatives by the same overall sign; the remaining positive factors and radial orientation are the same. Hence J_02 and J_01 have opposite strict signs. Switching only the latter to tree gauge makes M and E have the same sign.

The Walsh formula now gives the exact physical coefficient
```
K(α,β,γ)=αβ E+[γ(α−β)−(α+β)] M.
```
For (-1,-1,+1) it equals E+2M≠0. In fact (-1,-1,-1) gives the same winner. The full-chain consequence follows from the previous localization theorem, not from an assumption that other positive-width prefixes vanish individually. This classifies all seven nontrivial signed K4 coefficients at this source but makes no analogous source-generic or physical renormalization claim.

[Exact unequal-time permutation and sign replay](check_detached_k4_named_winning_labels.py).
