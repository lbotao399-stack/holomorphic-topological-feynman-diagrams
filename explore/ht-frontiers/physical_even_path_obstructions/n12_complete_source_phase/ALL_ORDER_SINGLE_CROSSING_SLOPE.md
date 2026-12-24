# Universal strict slope bounds in the single-crossing HT source region

Let A(w,y)=E P(w+yX), y>0, with X the mean-one symmetric uniform sum normalized to support [0,2] (any m≥2). Suppose P is strictly positive on [δ,H) and strictly negative on (H,∞), for some H>δ; we make no assumption below δ. At any root A(w,y)=0 with w≥δ, the support must straddle H, since otherwise the integral has exactly one nonzero sign. The scale density ρ(z)=f((z−w)/y)/y vanishes at both endpoints, and both parameter derivatives are integrable with no boundary contribution. This includes m=2: the translated cusp of the continuous density contributes no atom in the first derivative, and the interior scores are used almost everywhere. Smoothness of A also follows directly from its polynomial expectation.

At fixed y the translate score D_w=∂_w log ρ is strictly increasing in z. At fixed w the left-anchor scale score D_l=∂_y log ρ is nondecreasing, strictly increasing outside the first support cell, by the all-m scale theorem. At a zero one can subtract the score value at H (or a value between its two limits at a knot). Since P has opposite signs on the two sides, A_w<0 and A_y<0. For the second strict inequality, if H is in the first cell, the uppermost nonempty part of the support still lies in the strictly increasing score region; if H is beyond the first cell there are again strict pairs. Thus no assumption locates H relative to a specific knot.

Now fix the right anchor b=w+2y instead. By reflection X→2−X the parameterized density is f((b−z)/y)/y, with scale score D_r=∂_y log ρ at fixed b. It is nonincreasing in z, strictly decreasing away from the last support cell. The same sign argument gives ∂_y|_b A=A_y−2A_w>0. Combining the three strict statements,
  A_w<0,    0<A_y/A_w<2,    −2<dw*/dy<0.
For raw source ξ=r w and y=1/g the slope is therefore
  0<dξ*/dg<2r/g² .
Between any two gauges g₁<g₂ on a connected branch staying in this region the growth is strictly between zero and 2r(1/g₁−1/g₂). On a low region where instead P′>0 across the whole support, the same slope bound follows separately from A_y/A_w=E[X P′]/E[P′]∈(0,2).

## Explicit margin and root-count implication

At any such upper root let M=∫_(z<H)Pρ=∫_(z>H)(−P)ρ>0. Normalize those two measures by M. For an increasing score D, let L,U be independent draws on the lower and upper sides. Then minus the corresponding derivative equals M E[D(U)−D(L)]. For any closed interior subintervals I<J on the two sides with a strict score gap η=inf_J D−sup_I D>0, this is bounded below by
  M · Prob(L∈I) · Prob(U∈J) · η .
The reversed score gives the same formula after reversing its sign. This supplies strict pointwise margins and a route to uniform compact bounds whenever the three factors are independently bounded below. It does not assert a universal positive numerical slope margin for arbitrary P and support.

Every zero above the cutoff is a simple strictly downward crossing, so there is at most one. If the leading coefficient is negative, A(w,y) tends to −∞ as w increases. Then a root strictly above δ exists precisely when A(δ,y)>0; if A(δ,y)=0 there is only the simple cutoff root in [δ,∞), and if A(δ,y)<0 there are no roots there. Thus there is no concealed fold or branch creation in this region. The theorem requires an independently certified pure sign pattern and gives no count or phase transfer below the cutoff. It does not replace graph-specific gates.
