# Internal review of Paper III, Supplement S.11

I checked [the transfer supplement](../../papers/III_holography/sections/metric_transfer_supplement.tex) against its scientific sources and its use in [the main theorem](../../papers/III_holography/sections/physical_curvature.tex). I accept this section within the stated formal flat, translation-invariant, equivariant and homogeneous setting. The main result concerns first order in the physical correction, at every field arity. The separate two-loop cancellation is evaluated on one cycle. These limits are retained in the theorem, conclusion and revised open problems.

## Ranks and representative changes

For [zero momentum](../../explore/sugra-11d-qme/curvature-coupling/linear/zero.md) the separate charge blocks give \(10+5+1=16\), \(10+25+55+26+5=121\) and \(5+25+5=35\). The six-dimensional compensating Lorentz image adds no rank to the bosonic rows. Only the first two blocks have separate dual copies. Thus the differential has rank \(2(16+121)+35=309\), and the residual dimension is \(1386-2\cdot309=768\). Omitting the open-algebra block would give an incorrect count.

In the [linear symbol](../../explore/sugra-11d-qme/curvature-coupling/linear/symbol.md) test the scalar path gives \(4-1=3\) with positive real Clifford sign and the covector path gives \(-3\). Both change sign for the other orientation. A least-degree coefficient in any relation on the twelve generators is isolated by the complementary exterior monomial, so the nondegenerate top pairing gives the entire \(12\cdot 2^6\) space. In the second-order commutator the first holomorphic symbol crosses five exterior letters in the \(X\)-to-scalar term. This equates its coefficient with the density-to-covector one. The three closed directions in S.11 agree with those from the three changes of basis. In the pairing correction a positive derivative raises twice mass by at least two. Across \([-3,6]\) the fifth power vanishes and the displayed truncation is sufficient.

After the transverse and divergence reductions in [the tree calculation](../../explore/sugra-11d-qme/curvature-coupling/linear/trees.md), the two counts give \(3D=9-r-2t\). Since \(D\ge n\ge3\), only the ordinary full-wedge cubics survive. The dependent last momentum is safe because the tensor product of the preceding transverse quotients embeds in a free module over their independent momenta. The argument for recursive canonical changes uses the first differing arity, so equality of the normalized cubics is essential.

## The one-dimensional bound

Eliminating \(h,k\) in the [arbitrary-component equations](../../explore/sugra-11d-qme/curvature-coupling/even-weights/engineering.md) gives \(3(D-l)=8+r+2t\). The five exterior types are exactly those printed. When a potential is marked on any of the first four types, the remaining possibilities have \((D,w,b)=(6,1,0),(8,2,0),(8,2,1)\). The minimum pole orders after extracting translations are \(10,6,8\) against capacities \(1,2,1\). In the pure degree-eight test the coefficients of the leading linear traces in \(T_2,T_3\) are \(-1/3,1/10\), consistent with the sign and factor in the first nonzero differential.

For the surviving conserving frame the fifth-index counts can be obtained without enumerating all tuples. In potential counts \(1,3,5\) they are
\[
 3^4=81,\qquad 3\cdot4\cdot3^2+2\cdot3=114,\qquad
 \binom53 4^2=160 .
\]
The middle count distinguishes two fifth-direction covectors and no such vector from three such covectors and one such vector. The [integer frame elimination](../../explore/sugra-11d-qme/curvature-coupling/rigidity/README.md) leaves
\[
 355-(75+106+159)-(4+9+1)=1.
\]
This gives an upper bound. The closed characteristic minor supplies a nonzero class, since a four-slot primitive with a single potential has only three independent momenta and one other covector. It cannot form the required determinant. The three sectors rescale as \(1,g,g^2\) once \(g\ne0\) is fixed by the cubic test.

## Conversions, Euler derivative and sign

The [mixed homotopy](../../explore/sugra-11d-qme/curvature-coupling/walker/gauge.md) uses negative exterior parity for \(\Gamma_t\). Its metric shifts \(m,2q\) then give the three-form shift \(-m-qI\). On the off-diagonal chain test the extra real-leg spinor pairing vanishes by the same mixed metric equation. Thus the two types of potential in the [three-wave test](../../explore/sugra-11d-qme/curvature-coupling/walker/cubic.md) carry a common conversion. Independently ordering the eleven covectors in the six polarizations in S.11 gives six signs \(+1\), including the signs from the two terms of the first momentum. For instance the antiholomorphic and real word of the listed order has indices \(3,t,4,5,1,2\), with ten inversions when \(t\) is last in the reference order. The two-leg blocks commute past the holomorphic factors. The factor \(1/6\) is used once, giving \(g=-a^3\).

For the [local metric test](../../explore/sugra-11d-qme/curvature-coupling/walker/local.md), the noncommuting test fields give \([H_1,H_2]=uv(b^2-b)\partial_2\), forcing \(b=1\) on the invertible branch. The arbitrary compactly supported variation must precede evaluation on the constant elliptic potential. At a normalized center \(X\) and its first derivatives vanish. Consequently the part of the gravitino-antifield coefficient linear in \(X\) makes no contribution to the first jet of that coefficient. Its remaining parallel piece pairs with the natural physical Euler derivative to give a global divergence. The natural tensorial choice is supplied by [the first antifield lift](../../papers/III_holography/sections/stationary_supplement.tex).

In a boundary or comparison change the varied equation gives \(\int P^jH_jc\). Divergence freedom gives the minus sign in \(-H_jP^j\). Normal coordinates force at least two holomorphic derivatives on every nonzero factor. With eight derivatives including an antiholomorphic one there can be at most three factors. A mixed product then contains one surface with one factor, annihilated by its divergence after independent rotations. For each of the two remaining powers the [three-metric evaluation](../../explore/sugra-11d-qme/curvature-coupling/walker/boundaries.md) has numerator \(65537-256(256+1/256)=0\). The constant numerator is \(65537-512=65025\). This argument does not require a globally defined primitive of a local boundary.

On the elliptic variation the fourth Chern number is \(24^2\). The character factor is \(-(2\pi)^{-4}/24\) and the physical coefficient is \(-(2\pi)^4\beta_{\rm ph}\). Multiplying by \(a\) and comparing to the unit minor therefore gives \(\lambda=a\beta_{\rm ph}/24\). This also yields the signed phase ratio \(-\sigma^2/(1024\cdot24^3\pi^{10})\) used in the next section.

## Replay and manuscript scope

I reproduced the stored JSON byte for byte by running each matching Python file with the bytecode cache disabled in its own directory under [curvature-coupling](../../explore/sugra-11d-qme/curvature-coupling/README.md). The eleven stems were

* linear/zero, linear/symbol, linear/trees
* even-weights/engineering, rigidity/frames
* walker/gauge, walker/cubic, walker/calibration, walker/compact, walker/local, walker/boundaries

All seven scientific repository keys in S.11 resolve to files identical to the corresponding blobs in the local scientific checkpoint 7bb34b9. I checked the section label and the text in the rendered supplement. The build inventory reports 44 main and 50 supplementary pages. The [companion review](2026-12-13-paper3-sections.md) covers the adjacent new sections. The revised manuscript description distinguishes the level-36 result at eighteen flavours, the one-flavour quantum result through level 24 and the first physical correction. The revised Wilson problem distinguishes the companion bending calculation from the direct higher-order coupling question.

This is a substantive addition to the holography manuscript under the paper-writing item D3. The underlying curvature, brane and graph results already have their own scientific scope and should receive no duplicate credit for their exposition. The full obstruction class and the punctured-bulk comparison remain separate problems. This internal check supplies no external referee decision, authorship decision or publication.
