# Complete ordinary evaluation of the weight-fifteen B201 universal moment

Let B201 = B_{2,0,1} = B(6,I3) in the normalizations of period_universal_branch_jump_ordinary_theorem.md, with I3=(X+Y)(2X−Y)(X−2Y). The normalized plane factor other than I3 is invariant under the swap X↔Y and under inversion sending X↦−X, because the F power is even and d²z/(z−z̄)^2 is invariant. Expanding I3 and integrating therefore gives the same value with I3 replaced by −6X²Y. This is a statement about the full plane integral, not about pointwise polynomials.

The exact two-sided square Mellin calculation with I3 yields 7,099 ordinary descending words, digest 6cf5d7158483c797654e63655e2844c1216281fca4bb1b5be7b3241577715592. The one-sided Mellin followed by outer HPL shuffle, using the −6X²Y replacement, yields 4,090 ordinary words, digest 2134318875dcdf9ddc317bea0c63f9011aa18def392ad4719c4bd122466826f6. These two different word vectors reduce to the same 28 exact ordinary BBV coordinates using mzv15.prc.bz2 (534,198 bytes, SHA-256 737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747). The one-sided shortcut can exchange monomial order safely here: every expanded term of X² contains a log t or log u and hence vanishes with a positive power at the coupled upper corner, so each term is separately absolutely integrable against the double-pole kernel.

Full exact coordinates and quotient-rank assertions are in period_universal_weight15_B201_ordinary_replay.py. The rational Hölder interval replay proves
```
3171.7295952539611537126432979671928956346
  < B201 <
3171.7295952539611537126432979671929033581.
```
Independent direct square quadrature agrees. The exact primitive coefficients on (ζ(9,3,3), ζ(7,3,5), ζ(6,4,3,1,1)) are (125867520/11, −484382592/77, −920678400/11). Applied to exact ordinary coordinates, the Hoffman span has rank 28, lower-weight products rank 24, adjoining ζ(15) gives rank 25, and then adjoining B201 gives 26. The previously checked strict q5 seven-star graph's weight-15 coordinates (1832/99,3571/165,−160/11) are not proportional, increasing this rank to 27 if included as well. Numerical interpretation uses the external checked Hoffman independence theorem; no transcendence or independence claim here is proved solely by the coordinate computation.

