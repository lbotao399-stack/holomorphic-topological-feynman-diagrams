# Higher H short-path transfer: genuine series tensors and the obstruction to direct-edge bundles

For the fixed ordered mixed H≥1,T=1 exterior primitives, the literal H=1 operation of adding a two-edge parallel arm to an **existing direct edge** does not extend: that triangular subgraph has two relative vertices, three edges, and Euler margin 2−H. It is already saturated and identically exterior-zero for H=2, and oversaturated for H>2. This is true at finite heat widths, before any shape extraction. The useful higher-H replacement removes the direct edges and uses pure short-path segments. The following two exact projective families have independently convergent shape factors.

Set d=2H+1, ω=dbar z_1∧…∧dbar z_H∧du, v(p)=(bar z_1,…,bar z_H,u/2), e_i=∂_(bar z_i), and C_H=(-1)^binom(H,2)(−2i)^H (one real block conversion). A short path 0→a→p with the centered source z_(a,i)−z_(p,i)/2 has exact transfer

    c_H |p|^(2−d) i_(e_i) i_(v(p)) ω,
    c_H = (−1)^(H+1) C_H π^(d/2) Γ(d/2−1).

For this local orientation, extract the internal anti-top volume first. Putting a single internal argument into the second H-form supplies a minus from p−a, and (i_(v(a))ω_a)∧α_a converts to volume with sign (−1)^H. The second contracted vector v(p)−v(a) can then be replaced by v(p), since repeated insertion of v(a) vanishes. Under fixed-p Gaussian conditioning the centered source matches its antiholomorphic coordinate by the complex covariance D=s_1s_2/(s_1+s_2); parallel means drop. In inverse rates the mass times covariance D^(d/2+1) cancels the edge powers; sum S=s_1+s_2 and its unit simplex leave dS S^(−d/2). Substitution A=1/S gives A^(d/2−2)dA and factor Γ(d/2−1)|p|^(2−d), with the stated normalized phase. In particular two or more pure short paths on one segment require their total residual degree number·(H−1) to fit the horizontal dimension H; in H≥3 at most one survives.

## H2: a one-then-two scalar piece

Between 0 and x use one short path through a with centered index i∈{1,2}. Between x and y use two short paths, with increments b,c measured from x, and centered indices 1,2 in that order. Keep relative internal blocks (x,a,b,c), edge order [a,x−a,b,y−x−b,c,y−x−c], and any homogeneous holomorphic midpoint source f(z_x) of degree j. The piece has E=6,n=4,D=0. Set m=3−i and κ_1=−1, κ_2=+1. Its exact scalar transfer is

    −8 π^11 κ_i /|y|² · [
      u_y² B(j+1,3/2) (∂_m f)(z_y)
        +(bar z_(y,m)/2) B(j+2,1/2) f(z_y) ].

Thus i=1,f=z_(x,2) gives +(32π^11/15)(u_y²+2|z_(y,2)|²)/|y|², nonzero in the explicit fixed order. Taking i=2 and corresponding source flips the sign while exchanging hol labels; if the two second-arm centered indices coincide the transfer is identically zero already by wedge order.

For verification let A_i(p)=i_(e_i)i_(v(p))ω. At H2,

    A_1=−bar z_2 du+(u/2)dbar z_2,
    A_2=+bar z_1 du−(u/2)dbar z_1,
    A_1∧A_2=(u/2)i_vω.

Each short arm has c_2=−2π³. The three residual one-forms move past three internal 3-blocks with net minus, and placing the x cofactor before the three already extracted internal volumes supplies another minus, so those reorders cancel. With q=y−x and Δ_m=(u_y bar z_(x,m)−u_x bar z_(y,m))/2, the central cofactor is κ_i(u_q/2)Δ_m. The x volume factor is +4. Thus prior to scalar rate integration the phase/conversion prefactor with u_q Δ_m is −16π⁹ κ_i. The q two-form pullback on the x differential slots is even.

At fixed ratio τ=B/(A+B), the conditional x Gaussian mass is π^(5/2)(A+B)^−5/2 and means are τy. Complex covariance is (A+B)^−1 and top covariance half of it. Conditional expectation of u_q Δ_m f is [u_y²(1−τ)τ^(j−1)∂_m f(z_y)+(bar z_(y,m)/2)τ^j f(z_y)]/[2(A+B)]. The first effective rate has weight A^(1/2); the second, being the sum of two rates of weight 1/2 each, has weight B² and its internal split was a finite beta. In the direct equivalent radial normalization the denominators are Γ(3/2)Γ(3). The common A+B scale integrates to [τ(1−τ)|y|²]^−1. The two remaining shape moments are exactly B(j+1,3/2) and B(j+2,1/2), both absolutely convergent; j=0 simply deletes the derivative term. Combining factors gives the displayed normalization.

## All H≥3: serial two short paths and a hub tensor

Use one short path 0→a→x with centered index i and one x→b→y with centered index l. The b position is an increment measured from x. Keep internal blocks (x,a,b), edge order [a,x−a,b,y−x−b]. This piece has E=4,n=3,residual degree H−3. For any homogeneous holomorphic midpoint test f of degree j, the exact residual hub form is

    (−1)^(H²−1) C_H³ π^(3d/2) Γ(H−5/2) B(j+1,2) |y|^(5−2H)
       · Σ_k (∂_k f)(z_y) i_(e_i) i_(e_k) i_(e_l) i_(v(y))ω_y .

It vanishes on the constant source, and on terms with a repeated i,k,l. In H=3 and distinct i,l,k, this is scalar and equals

    −256 i π^11 ε_(i l k) B(j+1,2) · (u_y/|y|) (∂_k f)(z_y).

For H>3 it is an actual higher-degree residual form, not a scalar extrapolation from H1.

To derive it, each arm gives c_H and a residual form i_e i_vω. Commuting the first residual past the second arm's internal anti-top block supplies (−1)^((H−1)(H+1)); placing the central x block before both extracted arm blocks gives an even sign. To fill x, the second residual must supply exactly two x slots; its q=y−x pullback of these two directions has sign +. The first residual i_(e_i)i_(v_x)ω_x makes those two directions v_x,e_i upon exterior extraction. Hence the remaining cofactor is i_(e_i)i_(v_x)i_(e_l)i_(v_y)ω_y; the v_x subtraction from v(y−x) drops by repeated insertion.

Condition on y with the same τ=B/(A+B). The constant conditional v_x mean τv_y drops again, so only one complex position-source pairing survives, supplying (A+B)^−1 τ^(j−1) times Σ(∂_k f)(z_y)e_k. A and B each have weight A^(d/2−2), B^(d/2−2), with radial normalization Γ(d/2−1)^2. The x Gaussian mass supplies π^(d/2)(A+B)^−d/2. The common scale exponent integrates to Γ(H−5/2)[τ(1−τ)|y|²]^−(H−5/2); this is strictly convergent for H≥3. The remaining projective measure is exactly τ^j(1−τ)dτ, giving B(j+1,2), with both endpoints independently integrable. This cancels the arm gamma denominators and gives the tensor above. For H≤2 two single short paths do not have enough residual degree to fill the central block, consistent with the separate H2 one-then-two result.

The independent exact exterior replay verifies the short-arm cofactor signs for H=1…4, the full H2 internal signs and H3 scalar orientation, and the higher residual cofactor in H=3…6. Its exact beta/gamma algebra checks the normalized H2 example and H3 scalar. No source-shape sum or divergent part was traded between these piece masters. Use of these residuals at collapsed y belongs to a full graph with the previously proved projective gluing limits; these formulas are fixed-separated-terminal tensors, not arbitrary distributions at y=0 or arbitrarily weighted marks.

[Exact exterior and Beta replay](worldline_higher_h_short_path_series_tensor_replay.py).
