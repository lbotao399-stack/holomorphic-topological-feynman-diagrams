# Exact two-terminal passive ear replacement and longer-chain angular veto

A simple two-edge ear with one degree-two internal site has a reusable paired real-angular reduction that is stronger than the earlier zero-centered sign-mark example. After integrating its internal real normal and an available full split angle, any bounded real profile of finite variation at the internal site is replaced by an explicit complementary-error-function kernel. The ordinary hol path simultaneously contracts to a single effective edge when the internal hol divergence is zero. The statements below concern the centered normalized Schwinger setup and explicitly distinguish local fiber identities, complete split integration, and cutoff-restricted domains.

## Exact paired differential pushforward

Let x0,x1 be exterior real positions and let the internal position be x. By sign switching inside the ear and multiplying the two row conventions by constant signs, write its real heat coordinates as

    q1=(x−x0)/sqrt(t1),  q2=(x1'−x)/sqrt(t2),

where x1'=σ x1 uses the product image sign σ. If the switch reverses x, substitute f(−x) for the internal profile f. Set s=t1+t2, α=t1/s=sin²φ, q=(x1'−x0)/sqrt s and y=cosφ q1−sinφ q2. Then

    x = m + b y,
    m=(1−α)x0+α x1',   b=sqrt(s α(1−α)),
    dq1∧dq2 = −dq∧dy − q dq∧dφ − y dy∧dφ.

No other edge touches the internal x. Hence in a fiber convention with dy first, integrating the two real **closed surrogate** factors against f(x) gives exactly

    π^−1 e^(-q²) [ H_f(m,b) dq − M_f(m,b) dφ ],
    H_f(m,b)=∫_R e^(-y²) f(m+b y)dy,
    M_f(m,b)=∫_R y e^(-y²) f(m+b y)dy.

The middle −q dq∧dφ term lacks the internal dy and cannot supply it. This identity is valid even if the hol sector has a separate split-angle contribution: then the H_f dq term need not disappear. For locally BV f with finite total variation, integration by parts against the finite Stieltjes measure df gives

    M_f(m,b)= (1/2) ∫_R exp[−(m−w)²/b²] df(w).

It also applies to bounded C¹ functions with bounded derivative by the usual Gaussian integration by parts. In particular for f(x)=e^(iκx), M_f=i κ b sqrt π/2 · exp[iκm−κ²b²/4]. These formulas fix the relative normalization of the two paired outputs before any graph-specific wedge contraction.

## Passive hol contraction and the complete split kernel

If the internal site has zero hol divergence and no other edge, its two ordinary currents agree. Every ordinary circuit through one segment traverses the other, so after same orientation the cycle columns coincide; the hol Gram and source equation therefore use the sum s only. For instance a source current solution may be taken equal on the two segments, as conservation requires. Hol angular rows contain no dφ in variables (s,φ), and contracted data equal the single effective ordinary edge of time s. This conclusion is unaffected by the real image product σ. In a complete projective term whose split angle is independent and must be filled by the ear's real wedge, only the −M_f dφ component contributes.

For any real threshold w, the outer exponent exactly completes the square:

    q²+(m−w)²/[s α(1−α)]
       = (x0−w)²/(s α)+(x1'−w)²/[s(1−α)].

Since dφ=dα/(2√[α(1−α)]), integrate the entire split interval 0<φ<π/2. In the displayed dy-first signed convention the resulting normalized surrogate scalar is

    −(1/4) ∫_R erfc[(|x0−w|+|x1'−w|)/√s] df(w).

Without the two per-edge π^−1/2 thermal normalizations it is −π/4 times the same integral. To prove the elementary identity used here, take A=|x0−w| and B=|x1'−w|. The convolution in total time s of t^−1/2 e^(−A²/t) and t^−1/2 e^(−B²/t) has Laplace transform π/P · exp(−2(A+B)√P), using the one-dimensional Gaussian Laplace integral. That is precisely the transform of π erfc((A+B)/√s), including A+B=0 by continuity. The Stieltjes integral and split exchange are legitimate by total variation of df and the bounded split kernel. The signs attached by vertex switching and graph wedge orientation remain separate.

Thus a centered sign mark gives the scalar −(1/2)erfc[(|x0|+|x1|)/√s] in this convention, independent of the image product. A threshold not centered at zero makes the relevant endpoint distances (and generally the image dependence) explicit. Every bounded nonconstant monotone increasing internal profile gives the same strict scalar sign at all finite endpoints and s>0, since erfc is strictly positive at finite argument and df is a positive nonzero measure. A constant interior profile gives zero in a split-saturating term. If the rectangular cutoffs restrict α at fixed s, one must integrate the **truncated** split kernel, not apply the complete erfc formula; it is valid directly in complete split projective sectors or after a separately justified complete-angle limit. Likewise conversion to the **original** real heat wedge uses the global number of real time slots, not an extra guessed ear-local power of two.

## Longer isolated passive chains: projective rank veto

Consider a homogeneous low projective block with a length L simple serial two-terminal path whose L−1 internal sites are otherwise isolated and have zero hol divergence. Assume the candidate projective form is the normalized scalar-profile form of full degree on the low normal and projective time space (the setting of the earlier affine low-chart factorization). All ordinary currents along the chain agree, every cycle column on the chain coincides, and the hol Gram/source and angular rows depend only on the aggregate chain time s, not on its L−1 independent split variables. Fix the common projective scale by s. The L−1 internal real normal coordinates and L−1 split angles then give an exclusive tangent subspace of dimension 2(L−1); no other real edge form or hol row sees these directions. Only the L real factors on the chain can supply them. For L≥3, 2(L−1)>L, so the entire candidate top form is zero identically.

This is a **local differential-rank veto** for complete homogeneous low projective terms, even if extra edges elsewhere restore the total graph's E=2n−1 degree. It is stronger in that context than the global literal-subdivision degree shortfall. The argument does not discard an arbitrary finite rectangular face with a constrained split at nonhomogeneous physical positions, or a chain with additional internal couplings/sources. For the homogeneous low projective candidate the form factors are common-dilation basic, so checking zero on s=constant compares with any other radial representative of that same low term.

The independent replay check_passive_ear_erfc_replacement.py verifies the exact wedge signs, endpoint square completion, erfc derivative and local rank count. No claim about a general positive fully summed graph follows solely from this local scalar sign gate.
