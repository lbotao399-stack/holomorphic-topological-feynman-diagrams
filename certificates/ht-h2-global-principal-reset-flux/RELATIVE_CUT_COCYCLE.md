# Reference-transport cocycle as a pair of signed cut chains

Here J00=2π/1287, and all amplitudes are the same-point T=0 physical split-cube source at a=i+w, b=−a/(1+a). The statement addresses local analytic transport and fresh principal evaluation of this cube, not a relative-homology equivalence of the complex outer contour or a new ε-matched contour theorem.

## One analytic half-cube kernel, two sheets

Write m=(x+z)/2 and d=(x−z)/2. On the half cube Ω₋={d<0}, the reference U_i has negative real part d y, while V_i has positive real part −d(1−y). Both star ratios to the center satisfy |Z_w/Z_i−1|≤4|w|. Hence for |w|<.01 the bright star on this whole real shape half avoids the *positive* real ray and the dark star avoids the *negative* real ray, except on irrelevant boundary zero sets. Define K_L(w) using the logarithm Arg U_w∈(0,2π) on that half (cut along the positive ray) and the usual principal log for V_w. With the actual rational signed numerator, this is a holomorphic pointwise kernel on the target disk. The complement sends Ω₋ to Ω₊, exchanges bright and dark, and leaves the actual source and positive volume unchanged. The known uniform frozen geometric bounds justify holomorphic integrals of K_L over any fixed measurable subset of Ω₋. No crossing is being suppressed: K_L is a specifically chosen smooth sheet, not the fresh principal value of the bright star everywhere.

For a real reference r, and also a small complex reference r, define the single real scalar
g(r)=Im f(r)/Im a(r),   f=ab−b=−a+2−2/(1+a).
In Ω₋ introduce λ=−d/m∈(0,1), Y₀=m(1−λ²), and Y_g=Y₀/(1+gλ). Then Im U_r=(Im a(r))m(1+g(r)λ)(Y_{g(r)}−y). Thus at the reference the fresh principal value equals the K_L sheet for y<Y_g, and its negative for y>Y_g: the Arg difference is exactly 2π on the latter, giving (−1) for exponent −11/2. On the dark star there is no such convention change in this half. Both pieces are tracked with this same sign under analytic continuation to any target w in the small disk.

Define the two chains A_g={shape in Ω₋: y<Y_g}, A_g^c={shape in Ω₋: y>Y_g}, for real |g|<.02. The reference-seeded amplitude transported to w is exactly
F^[r](w)=𝒯(g(r),w),   𝒯(g,w)=2 J00 [∫_(A_g) K_L(w)−∫_(A_g^c) K_L(w)].
The right side accounts for the reflected half with its correct equal sign. In particular fresh principal evaluation is F_ord(w)=𝒯(g(w),w) wherever the principal choice is evaluated; for all complex |w|<.005 the scalar g(w) lies in the stated real interval, and all real references |r|≤.01 also lie in it. The zero-cut surfaces are measure-zero since their ordinates have nonzero slope.

Thus for any two references r,s in this range the precise correction at a **common target** w is
C(r,s;w)=F^[s](w)−F^[r](w)
=4 J00∫_(Ω₋)(1_(y<Y_g(s))−1_(y<Y_g(r)))K_L(w).
This is a single signed integral over the band between the two reference cuts, with an exactly reflected counterpart already included. For r<s real, g decreases and Y increases, so the band is simply Y_g(r)<y<Y_g(s) with positive orientation. In all cases C(r,s;w)=−C(s,r;w) and C(r,s;w)+C(s,t;w)=C(r,t;w) by indicator telescoping. Importantly each summand uses the same analytic target kernel, not fresh principal integrands evaluated at differing reference values. This is the usable signed-cut cocycle. These are relative chains with their two sheet boundaries at the reference cut, not automatically closed cycles relative only to the physical cube faces. Changing the reference changes a lifted cut boundary; this calculation does not authorize a contour deformation in the original outer integral.

## Joint holomorphic cut primitive and analytic composition

For real g differentiating that moving split boundary gives
∂_g 𝒯(g,w)=𝒬(g,w)=4 J00∫_(x<z) (∂_g Y_g) K_L(w;x,Y_g,z) dx dz,
where ∂_g Y_g=−λY_g/(1+gλ). This differentiation is through the real ordinary split coordinates while holding the chosen analytic sheet fixed. It requires no principal reset on the ordinate Y, since this left logarithm is regular through its *negative* real ray. The same integral extends jointly holomorphically to independent parameters |g|<.02, |w|<.01 as follows.

Allow Y_g to be complex only in this formula. At the base real cut Y₀, U_i=−A₀, A₀=mλY₀, and V_i=mλ W₀, W₀=1−Y₀−iλ. Seed the bright factor with its above-cut left-log value at −A₀ and the dark factor with its principal value at W₀. The differences in U_i,V_i for complex displacement ΔY=Y_g−Y₀ are exactly (d−i m)ΔY,(d+i(1−m))ΔY. Use |ΔY|≤|g|λY₀/(1−|g|) and |W₀|≥max(1−Y₀,λ). The target transport Z_w=f(w)X+a(w)Y, with X,Y the algebraically extended reference real and imaginary *coefficient polynomials*, then gives
|U_w(x,Y_g,z)/U_i(x,Y₀,z)−1|≤3|g|+4|w|,
|V_w(x,Y_g,z)/V_i(x,Y₀,z)−1|≤2|g|+5|w|.
For the first use X=dY_g and the second reference component m(Y₀−Y_g); for the second use X=−d(1−Y_g) and the reference imaginary slope (1−m). Both ratios stay in analytic logarithm disks (radius <1/4 suffices). For real g these determinations coincide with the prescribed K_L through the entire strip, so this indeed extends its derivative, not a different contour. The target numerator is rational in w and algebraic-polynomial in the coordinates, hence holomorphic there.

Dominated joint integration uses the same three physical corner powers as the nearby-reference flux argument. In λ≤1/2 and m≤1/2, E=(Y_g−m)/m=O(λ) and exact normal degree ten gives |N|≲m^18 λ^10. In λ≤1/2,m>1/2, the reflected normalization yields |N|≲(1−m)^8 λ^10. At λ≥1/2, x,Y_g and U each preserve their appropriate bright small-pair factors, giving |N|≲m^18(1−λ)^5. These bounds remain valid for complex g,w (all coefficient functions on the compact disks are bounded, with the exact normal cancellations unchanged). Together with ∂_g Y_g=O(mλ(1−λ²)), the star ratio margins give the integrable weighted envelopes m^(7/2), (1−m)^(5/2), and m^(7/2)(1−λ)^(1/2), respectively, in m,λ. In particular the real boundary derivative can be taken by dominated convergence and the complex extension by Cauchy/Fubini on smaller polydisks. There is no corner continuation of the original principal cube in complex split variables asserted here.

The unique local holomorphic primitive is therefore 𝒯(0,w)+∫₀^g 𝒬(η,w)dη, jointly holomorphic and agreeing with the signed chain expression for real g. Hence the cocycle can also be integrated as C(r,s;w)=∫_(g(r))^(g(s)) 𝒬(η,w)dη. This makes the reference correction coherent without requiring any repeated reset of the transported kernel.

There is a useful analytic obstruction to hiding the correction: on the fresh-principal complex neighborhood F_ord(w)=𝒯(g(w),w) is real-analytic, and
∂_(bar w)F_ord(w)=𝒬(g(w),w)·[g(w)−overline(f'(w))]/[a(w)−overline(a(w))].
At w=0 the scalar last factor is (−1−i)/2. The full previously certified nonzero reference real flux gives 𝒬(0,0)=−J_x(0)≠0 since g'(0) along the real slice is −1. By continuity this derivative is nonzero at every point in a sufficiently small *two-dimensional* neighborhood of zero. Thus no holomorphic prescription can agree there with all fresh principal resets; the signed band correction is substantive. Adding the same holomorphically continued B_ext to either prescription changes none of these identities. The fixed-reference transport is itself holomorphic, with no local monodromy in its small target disk.


Run `python3 relative_cut_cocycle_replay.py ../ht-h2-complex-coefficient-local-branches/source_rows.tsv` for the exact cut-graph identities and the 718-row physical reflection. The signed full center flux is independently bounded in [the main certificate](README.md). The analytic identity does not require recomputing a spectral integral or changing any outer contour.
