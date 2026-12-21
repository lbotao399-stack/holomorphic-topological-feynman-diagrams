# Fifth W6 edge (34): global affine alphabet, actual symbol channels, and a bounded weight-three target

Scope: the full signed unsplit W6 Brown order 02→12→23→03→34 with gauge01. This continues the exact fourth-stage endpoint machinery. It proves an affine fifth alphabet globally, and isolates a concrete test for a surviving formal weight-three primitive. It does **not** report a completed fifth endpoint or nonzero weight-three coefficient. The prior nonzero fourth symbol is for the actual signed numerator.

## u=t34 dependence follows from graph contractions

Use the fourth-step outside polynomials a,b,c,d,f,g of period_w6_global_fourth_alphabet_and_scalar_companions.md (2g=f+b−c and g²=bf−ad) and set u=t34. They are each affine in u. More precisely
```
c'=d'=0,    a'=c,    b'=f'=g'=d     (prime = ∂/∂u).
```
For c,d we have deleted both z=23 and t=03 from the underlying coefficient graph and contracted x=02 (and contracted/deleted y=12 respectively), so vertex3 is attached only by u, a bridge. Their Kirchhoff polynomials are independent of u. For a',b' delete z,u and contract t instead, yielding the same graph with vertex3 gone as contracting the remaining u bridge. For f', coefficient of x·t·u with y=z=0, contract y,z and delete x,t,u; this merges vertices 1,2,3 and leaves the same remaining graph as the d coefficient (where the u bridge at 3 was contracted). Finally differentiate the first relation to get g'. These minor identifications preserve every outside edge and do not require generic numerical specialization.

Thus h=b−g and j=f−g, as well as c=h+j and d, are independent of u. The fourth affine letters are t, K=a+ct, L=b+dt, E=a+ft, H=a+(f−b)t, J=a+j t. Taking all fourth endpoint/leading coefficients and pairwise t resultants gives a **conservative affine fifth alphabet**
**{u, a, b, f, g, b+g, b−2g}**,
up to outside-only factors. Indeed the five nonzero-intercept t letters have only two intercepts a and b. Pairwise resultant of two a-intercept species is a times the difference of their slopes; the differences reduce to constants (c,h,j,d, h−j) or the listed b−2g, b,g. With L, the four resultants are
[L,K]=(b−g)², [L,E]=g², [L,H]=(g−b)(g+b), [L,J]=g(g−b)
in the consistent constant×slope-minus-slope×constant convention. No branch radical is needed for the fifth edge. This is an upper set, not an assertion every letter survives the signed endpoint.

At the previous pinned outside ratios (all remaining edges one except t06=2), the exact forest coefficient table is
a=13+21u, b=20+32u, c=21, d=32, f=37+32u, g=18+32u,
so h=2,j=19. The two conservative extra letters b+g and b−2g are 38+64u and −16−32u. These can be independently checked by selecting six retained tree edges from the twelve wheel edges, weighting their cotree complement by the indicated resistances and collecting coefficients in x,y,z,t,u.

## Exact actual weight-two arguments and a finer fifth symbol alphabet

The exact third log coefficients G₁,G₃ have possible t poles only at t=0 and t=−b/d; G₂ only at t=−a/j and t=−b/d. This extends the fixture residue calculation: use W=Ψ=g t+L z, V=L y+W+J. Then A=[−W²+(W+h t)V]/L, B=V, with physical lower W₀=g t, V₀=W+J. The rational z primitives have precisely the endpoint factors W=0, W=−h t, W=−J or KW+h t J=0. The log coefficient at W=−h t is built using A-pole terms only, with KW+h t J=−h² t² there; the W=−J coefficient uses B-pole terms and J only. The lower boundary term evaluates the Ψ primitive at W₀=g t. Thus these pole statements hold as rational functions of t before any hypothesis of a nonzero coefficient. A possible W=0 residue vanishes as in the prior full-slice endpoint proof (analytic x,y integral and analytic log K near W=0 for positive outside).

The Li₂ arguments from simple t residues, ignoring endpoint constants 0,1, are exactly contained in
```
at t=−b/d:    1−ad/(bc) = h²/(bc),    1−ad/(bf) = g²/(bf);
at t=−a/j:    1−j/c = h/c,    1−j/f = g/f,    1−bj/(ad) = gh/(ad).
```
The first of the second row is outside-only. All other arguments and complements use only the fifth letters a,b,f,g, not b+g or b−2g, in their variable dlog parts. Log-product and rational terms may have a larger rational prefactor alphabet, so this is specifically a top-symbol letter statement.

## Concrete nested residue target and what is not yet proved

Let ρ_i(u) be the residue of the actual signed G_i(t,u) at t=−b/d. The opposite residues at their sole other possible t pole are −ρ_i since G_i=O(t^-2). Modulo products of logs, the weight-two fourth expression is a sum of these three rational coefficients times the corresponding signed Li₂ combinations from the table. At the pinned outside data a,b,f,g have distinct roots. In the wedge basis
(a∧b,a∧f,a∧g,b∧f,b∧g,f∧g)
the two relevant variable tensors are
G₂ L-pole vector minus its J-pole vector: **(−1,−1,1,0,−1,−1)**;
G₃ L-pole vector: **(−1,−1,2,0,−2,−2)**.
For example the first is the sum of (a/b)∧(1/b) and [a/(bf)]∧[g²/(bf)], then subtract the J-side result g/f term and add the J-side 1−bj/(ad) term. Constants in letters are dropped only in this variable wedge test. These two tensors are independent.

At g=0 the G₁ residue is regular: its W=−h t evaluation only uses h constant and the t,L poles, which remain separated because b=h≠0. The G₂ and G₃ channels can respectively be singular because J collides with L and because W₀=g t collapses to zero. Therefore a nonzero simple u residue of **either** ρ₂ or ρ₃ at g=0 would prove a nonzero weight-three primitive symbol projected onto the last letter g and the antisymmetric first two slots: the two vectors above cannot cancel one another. Log products have zero projection to that antisymmetric part before the fifth integration, and higher-order rational poles integrate by parts to weight at most two there. This is a precise test on actual signed coefficients, not an inference that a candidate letter must survive. Even a nonzero primitive symbol would not by itself prove a numerical trilog term survives a specialized complete fifth endpoint.

There is a finite local coefficient method for the test that avoids rational interpolation over all u: use T=L(t,u), G=g(u), so t=(T−G−h)/d and J=(hG+jT)/d by ad=bf−g². At W=−J each Laurent summand in G₂ after the first two endpoint residues has the form polynomial in T,G times t^ℓ W^e /T^(13+n). Expand W=−(hG+jT)/d first in T at fixed G. For a monomial T^pG^q after multiplying the t^ℓ polynomial, the inner residue requires expansion order v=12+n−p≥0, and the outer simple G residue requires q+e−v=−1. The two affine Jacobians each contribute 1/d. The G₃ target uses W=G t instead and simplifies analogously. These constraints give a small target coefficient set, but straightforward dense five-variable F² expansion exceeded worker memory in a bounded attempt; no numerical or modular value of these **new** nested residues is asserted in this note. A sparse targeted product could implement this test without the full expanded square.

Reproducible pinned outside Kirchhoff check: count wheel spanning trees by selecting any six edges and testing that the grounded incidence determinant is nonzero. In each cotree monomial weight t06=2, other fixed edges1; retain its five membership bits for x=02,y=12,z=23,t=03,u=34. Read a=[t]U at x=y=z=0, b=[yt]U at x=z=0, c=[zt]U at x=y=0, d=[yzt]U at x=0, f=[xt]U at y=z=0, and g=(f+b−c)/2; this yields the exact table above. This finite check is independent of the actual signed residue replay already recorded for the fourth endpoint. No full five-edge integral was executed.
