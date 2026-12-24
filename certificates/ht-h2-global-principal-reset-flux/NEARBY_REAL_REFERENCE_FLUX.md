# Nearby-reference full principal-reset cut flux

On the real reference line a=i+u, |u|≤1/100, b=−a/(1+a), T=0, at each reference compare fresh ordinary principal evaluation to the local holomorphic transport seeded by that **same reference's** principal values. Denote the full derivatives of ordinary-minus-transport for a perturbation t and i t along the two directions by J_x(u),J_y(u). These are complete split-cube directional derivatives, not localized cut moments. Then
J_y(u)=J_x(u)/(1+u).
The function J_x is real-analytic along the interval and extends holomorphically as an **auxiliary flux function** to |u|<.02. Its strict negative real projection at u=0 persists on a real neighborhood (a very conservative explicit radius 10^-41 is given below). In addition the only possible exceptions to the full ordinary nonholomorphy on the whole compact reference interval are finitely many zeros of J_x. This is not monodromy of the full cube or analytic continuation of the actual off-real matched coefficient.

## Exact moving cut and counterpart side

Write S=(1+u)²+1, f=ab−b=F+iG with
F=2−u−2(1+u)/S, G=2/S−1, γ=F−uG=2(1+u²)/S.
For a physical reference star Z, Z_a=f Re Z_i+a Im Z_i. If near its negative-real cut, sign Re Z_a equals sign Re Z_i, since Re Z_a=γ Re Z_i+u Im Z_a, γ>0. Thus for a sufficiently small perturbation from any of these references the relatively small ratio disk allows bright flips only on d=(x−z)/2<0 and dark flips only on d>0. They cannot be simultaneous. Complement reflection interchanges the two half cubes and the branches, retains the signed source and positive measure, so their reset differences add exactly.

On d<0 use m=(x+z)/2, λ=−d/m in (0,1), 0<m<1/(1+λ), τ=1+Gλ. The bright cut on the real cube is the single interior ordinate
Y=m(1−λ²)/τ, U_a(x,Y,z)=−A with A=γ m²λ(1−λ²)/τ>0.
It stays interior since Y≤(1−λ)/τ<1, using G>−1. The companion is V_a=mλ W_u with
W_u=γ(1−Y)−(u+i)λ(1−G²)/τ.
Its imaginary part is strictly negative; its real part is positive and ≥.9(1−Y), since 1−Y≥λ(1+G)/τ makes the possible real negative correction ≤|u|(1−G)(1−Y). Also 1−Y is comparable to 1−m: the difference from the latter is mλ(λ+G)/τ and mλ≤1−m. Thus |W_u|≍(1−m)+λ uniformly on this interval. The bright imaginary ordinate slope is −mτ.

For a small real-direction perturbation t, the cut ordinate velocity is Y_x=−G'λ Y/τ>0. For i t, the imaginary derivative of f is F', and of a is 1; at the cut Im Z_i=−G Re Z_i, so the corresponding velocity is Y_y=Y_x(F'−G)/G'. Here F'−G=−4/S² and G'=−4(1+u)/S², giving exactly the stated ratio. The negative-real upper/lower bright boundary values still differ by −1. As at center, the real or imaginary moving strip gives its derivative as −2J00∫Y_direction H_- dx dz over the bright half (with H_- the reference physical source divided by its stars, bright approached from below, and J00=2π/1287); the dark half duplicates it by reflection. Both t signs give the same derivative because reversing the moving strip also switches its side.

## Uniform relative-strip control for the global derivative

At the chosen reference a, the perturbative branch ratio disk has a uniform O(|t|) radius. Any bright flip therefore lies in |Im U_a|≤C|t||Re U_a| and on d<0. Using Re U_a=γ d y+u Im U_a, absorb the small latter part: |y−Y|≤C|t|λ y, so y≈Y and |y−Y|≤C|t|λ Y. Then |U|≍A throughout the strip after perturbation. The variation of V from its cut value is bounded by C[(1−m)+λ]|y−Y|, since its ordinate slope has coefficients O((1−m)+λ); hence |V|≍mλ |W_u| throughout the strip, uniformly as the corners are approached.

The concentrated strip quotient divided by |t| has integrable bounds independent of the reference and t. In λ≤1/2,m≤1/2, D=(x−z)/(2m)=−λ and E=(y−m)/m=O(λ), so the universal normal order ten gives N=O(m^18 λ^10). In λ≤1/2,m>1/2 reflect and take m'=1−m: the normalized normal variables are O(λ/m') and bounded since mλ≤m', yielding N=O((m')^8 λ^10). At λ≥1/2 the actual small bright pair of coordinates plus the bright star have the fifth-order margin; y≈Y and its exact factor (1−λ²) give N=O(m^18 (1−λ)^5). The strip factor is O(|t|mλ(1−λ²)), dx dz=2m dm dλ. Combined with the actual two star lower bounds, the divided strip densities are bounded by C m^(7/2), C(1−m)^(5/2), and C m^(7/2)(1−λ)^(1/2) in those three sectors. This also gives quantitative separate trimming masses O(δ) at λ→0 away the far corner, O(δ^(9/2)) at m→0 or near m→1 (where λ≤2(1−m)), and O(δ^(3/2)) at λ→1. Dominated convergence justifies the full directional derivative and its reflection, not an inference from localized cut witnesses.

## Analytic flux and strict sign

Let P_u be the normalized split source N=m^18 P_u evaluated with D=−λ, E=(Y−m)/m=−λ(λ+G)/τ. From H_- phase −i times the positive power of A, the exact complete formula is
J_x(u)=8 i J00∫₀¹∫₀^{1/(1+λ)}
m^(7/2) [−G' τ^(7/2)/γ^(11/2)] P_u(m,−λ,E) /
[λ^10 (1−λ²)^(9/2) W_u^(11/2)] dm dλ.
At u=0 this equals the independently certified full global flux with Re J_x(0)<−1/1000 from Im M≥.047997041003. All algebraic functions in this formula may be extended in the **reference variable of the flux**, not in a physical cut chart, using F,G,γ,Y as the stated rational functions. On complex |u|≤.02, |G|,|γ−1|≤1.05|u| and τ,γ stay in their centered analytic disks. Let Y₀=m(1−λ²), W₀=1−Y₀−iλ. The explicit rational functions give |Y−Y₀|≤1.08|u|λ and |(1−G²)/τ−1|≤1.10|u|. Thus |W_u−W₀|≤6|u||W₀|; choose its analytic ratio power from the reference principal W₀. The source is algebraic-rational and analytic in this parameter. The same bright/reflected complex normal homogeneity bounds hold: for the normalized complex shape variables use their bounded polynomial coefficients and exact degree ten by radial max modulus, and for λ near one keep the explicit small bright coordinate and star factors. These give an integrable positive majorant on the entire complex parameter disk; dominated Morera proves holomorphy of the auxiliary flux.

For a conservative explicit bound, the three source envelopes just above may use M=12^20·14544: all 12 coordinate-color factors and 8 stars have normalized modulus ≤12 on the unit complex radial circles with |D|≤1, |E|≤2, and the bright corner factors obey the same 12 bound after extracting their small rim factors. The reflected normalization introduces at most m^-8≤2^8 when m≥1/2. The factor 8J00|G' τ^(7/2)/γ^(11/2)| is <16 on this disk. Since |W_u|≥.88 |W₀|, the three integrable sector multipliers over the preceding shape-power envelopes are less than 20000,62000,4100000 times M, respectively, from the direct lower denominator powers and the shape ranges ≤1. In particular |J_x|<10^35 on the complex parameter disk. Cauchy with radius .009 around |u|≤.01 gives |J_x'|<2·10^37. This very loose but explicit inequality shows Re J_x remains negative for |u|≤10^-41; continuity alone is of course much stronger qualitatively. Nontrivial analyticity on a neighborhood of the compact real reference interval proves there can only be finitely many real zeros there. At every nonzero J_x, the real ratio J_y/J_x=1/(1+u) cannot satisfy Cauchy–Riemann; fresh ordinary evaluation therefore fails complex differentiability, and differs from its reference-seeded transport to first order along the reference real line. This compares reference-local choices, not a global formula for unreset complex paths.


## Replay

The tiny exact geometry and source-support check needs Python and SymPy. It uses the authenticated mathematical data from the sibling certificate, without rerunning the 2D cut cubature:

    python3 nearby_reference_replay.py ../ht-h2-complex-coefficient-local-branches/source_rows.tsv

The input's SHA-256 is 127f3040159928c3282bc58cceb90adc32d4c6714174b0353e5f2a26b3674de1. The center sign is supplied by the independent full [global flux certificate](README.md); the analytic domination and finite-zero argument are proved above.
