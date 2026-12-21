# Exact elimination of every original path and return width on its full positive axis

For every even m=2r≥2 in the strict signed single-return (8+m)-loop family, at one fixed holomorphic source, the old return width and **all 2m new original path widths** can be integrated over their independently unrestricted positive axes. The exact result is a finite signed combination expressed using the old return-deletion determinant a and return-contraction cofactor d. The number of symbolic old active templates is bounded independently of m. This statement is an exact reduction on the positive moving-w germ; it is **not** a no-go theorem or exact evaluation for the remaining old active Schwinger integrals. The old two-contour proof cannot simply be interchanged with these full-axis integrals, as verified by a real positive collision below.

## Derived directly from the full fixed-source signed form

Keep the actual fixed source references ξ0,g0>0 and old cut currents as in the full-dimensional band proof ([full-dimensional band proof](full_dimension_rational_band_fixed_source_obstruction.md)). Here give the original widths **no band or equality restriction**. Here (c) is the original return width, and (g_i,t_i) are the two original widths on the (i)-th added path. The coordinate change is global:
```
0<b<∞, 0<v<m, g>bv,
u_i>0, Σu_i=1, q_i∈(0,1), Σq_i=v,
s=v/g, 1/c=1/b−v/g, r_i=1/(s u_i), g_i=q_i r_i, t_i=(1−q_i)r_i .
```
This is a bijection of full positive domains. The former geometric constraint coordinate Ξ=b⁻¹−v/g0 is now permitted negative. It never defines the physical source. Put Λ=ξ0+v/g0, so Δ=ξ0−Ξ=Λ−b⁻¹. Apply the already checked off-cut slot ledger for every point. Integrate the full g and u, q splits by the exact Beta, Dirichlet and cube-slice weights and change Ξ to b at fixed v (Jacobian b⁻²). The remaining exact signed integral is
```
C_r ∫_0^∞ b^−r ∫_0^m B_m(v) K_b(Λ) dv db,
C_r = g0^−m Γ(1/2)^m Γ(3/2)/Γ(r+3/2),
```
up to the common fixed orientation and universal network normalization. Use the actual effective signed kernel, not a source or sign approximation. Write A_b=A0+b C_e C_eᵀ, a=det A0, d=C_eᵀadj A0 C_e, D=det A_b=a+bd, h_j=C_jᵀA_b^−1C_e, J=C_eᵀA_b^−1C_e=d/D and Q=1−bJ=a/D. Current entries and marked covariances after extracting b/c and the a_i are:
```
old current j≠e: y_j^cut+(1−bΛ)h_j;
old return current: Λ Q+J;
old-old covariance: C_iᵀA_b^−1C_j;
ordinary old-new covariance: −b h_j;
return-new covariance: Q;
distinct new-new covariance: −b Q.
```
In particular all apparent b⁻¹ from Δ cancels in the actual current vector. If a marked return pairs with an old slot its covariance is h_j. Normalized old/new column determinants are unchanged and are included in K_b.

There are exactly eight old current slots and eight old marked slots (in addition to m new marked slots); h=r+4 is the number of marked pairs. Expand each old nonreturn current into cut and correction terms, and let k≤8 count inverse-bearing current factors. The return current, if present, counts as one such factor. Each contribution then has determinant exponent h+k+3/2. The inverse numerator is affine in b; the return slot always has numerator *independent* of b (either Λ a+d, an adjugate contraction with C_e, or a in a return-new pair). Thus b-degree is ≤h+k−1 before removing the b^−r measure. Every matching has at least r powers of b: ordinary new-new and old-new pairs each supply b, and the only exception is one possible return-new pair; then the remaining odd number of new slots requires an additional ordinary old-new pair. More explicitly if 2s new slots are paired to old, the exponent is r+s, or r+s−1 if the marked return is among those old slots. Hence each cleared numerator separately has b^r and no b=0 divergence. After multiplying by b^−r, numerator degree is ≤h+k−1−r=3+k≤11. There are no missing width-dependent source Jacobians: the b/c applies exactly once in every signed determinant term, and the fixed g0 factor comes from all dg_i currents.

## Joint absolute convergence on the positive germ

The old five cycle columns for x,y,z,w and e are exactly independent, and the residual old columns after omitting all five span the full eight-dimensional old cycle space (exact replay below). Their held weights are positive, so the residual positive matrix A_fix is uniformly positive. In particular det A_b≥c(1+b)∏(1+x_i), with x_i the positive old active widths, by the determinant lemma on those independent directions; it holds at zero limiting widths too. Every inverse-bearing old column contraction with its own active variable x_i is O((1+x_i)^−1) uniformly all other active variables and b. One proof removes that column and uses rank-one Sherman–Morrison: its pre-update squared norm has a uniform positive lower bound by pairing with a fixed dual vector orthogonal to all other varied columns, and the pre-update inverse norm is uniformly bounded. For a pair of distinct varied columns, introduce both updates last: their pre-update Gram block has a uniform positive lower eigenvalue by the same fixed dual vectors, so its updated off-diagonal entry equals the pre-update off-diagonal over det(I+diag(x_i,x_j)G), giving the **product** bound (1+x_i)^−1(1+x_j)^−1. This applies to return and internal active columns together. Every old active slot is either marked in precisely one pair or has its own inverse-bearing current (its baseline cut part is zero). Therefore it supplies its corresponding decay factor independently of the other slots. Old held slot factors are bounded.

For b≤1, a new-new or ordinary old-new pair has the needed explicit O(b), with the product bound counted above even if a return-new pair is present. The return current QΛ+J stays uniformly bounded; Λ ranges over a compact interval. This gives O(b^r) in K_b before the b^−r cancellation. For b≥1, any designated return slot is O((1+b)^−1) (Q and J are, and h_j retains its own active factor if relevant). Other pairs and source factors remain uniformly bounded after accounting for each old active slot: b h_j loses no active factor, bQ≤1, and (1−bΛ)h_j is bounded similarly. Together with determinant phase these bounds give an absolute integrable envelope proportional to
```
[1_{b≤1}+b^(-r-5/2)1_{b>1}] ∏_{i∈{x,y,z}}(1+x_i)^(-5/2)
```
uniformly for w in compact positive ranges, also bounded down to w=0 with the same A_fix. This is a sum of absolute envelopes for the individual oriented sectors, not a signed cancellation estimate. The earlier g,v,u,q convergence is independent of the same compact Λ and follows from the exact positive Beta/Jacobian and finite cube-slice integral. This establishes absolute Fubini on the actual positive germ. The next Beta calculation is pointwise at fixed old active widths; no complex contour interchange is used, nor is it necessary to split the post-Beta sum across each remaining active improper integral.

## Finite exact Beta and rational moments

For any b monomial n appearing in a sector with ν=h+k+3/2, its integral is
```
∫_0^∞ b^n (a+d b)^−ν db
  = a^(n+1−ν) d^(-n−1) B(n+1,ν−n−1).
```
Indeed a,d>0 on the physical germ, and 0≤n≤3+k<ν−1. All these Beta factors are rational (integer first argument, half-integer second), explicitly n!/∏_{j=0}^n(ν−n−1+j). The only v dependence is the degree≤8 polynomial in Λ. Its exact cube moments are
```
∫_0^m B_m(v) v^j dv
   = Σ_{k_1+…+k_m=j} multinomial(j;k_1,…,k_m) ∏_i 1/(k_i+1)
   = j! [t^j] ((exp(t)−1)/t)^m .
```
Consequently no one of the new original widths or the old return remains as an integration variable, without restricting any of their axes. All constants and signs are fixed by the original network form.

## Uniform old active master span at arbitrary even m

After factoring the a_i, all new-new rows are identical off-diagonally and all old-new columns are identical. For a fixed set S of eight old marks, group the Hafnian by the even subset T of old marks paired to new, |T|=2s. Exact number of choices for those new endpoints and the remaining new-new pairing is
```
m!/(m−2s)! · (m−2s−1)!! = (m−1)!! · 2^s (r)_falling_s .
```
This expression is zero if s>r and includes s=0 with the usual empty-matching convention. Multiply by the 2s mixed entries, the (r−s)-th power of the new-new entry, and the **old** Hafnian on S minus T. The factor a^(r−s) from the new-new entries combines with the a^(n+1−ν) above to remove the dependence of its active exponent on r. Thus there are only old fixed signed tensors (at most 128 choices of even T per old mark subset), old active deletion/contraction factors, and powers n≤11. Normalizing the common (m−1)!! times C_r gives g0^−m(2π)^r/(2r+1), plus a common (−1)^r when the new-new signs are factored. Every residual scalar coefficient is rational in r at fixed ξ0,g0: the falling factors are polynomials, cube moments through degree eight are polynomials in m, and the Beta factors are short rational products in r. The exponent a^(n+1−ν+r−s) and d^(−n−1) belongs to a fixed finite set, independent of r. For fixed rational old active widths and fixed rational source parameters, after removing the common π power and fixed network normalization, the result is a rational multiple of 1/√a. This does not imply all subsequent old active integrals are ordinary MPL.

## Concrete obstruction to using the old second contour on the unrestricted width domain

Let L(z,w;b)=L0(w;b)+z L1(w;b) be the original affine precision cross coefficient with the old held time a_parameter=1. In the full effective b axis the following exact resultant is not a unit:
```
Res_w(L0,L1) = −3006000000000000000(1002003 b−998990993)(1339002667 b+336003667667).
```
At b=998990993/1002003>0, w=1/997997000, L0=L1=0 exactly, hence L vanishes for *every* z. The former isolating second contour predicate needs L0 winding separately from L1 and the local root at finite z. That uniform proof does not extend through this interior all-width fibre. This is not proof that every alternative contour fails or that the unrestricted signed graph is ordinary. This exact Beta theorem bypasses the collision without using complex continuation.

## Replays

1. Actual ten-loop fixed-source off-support signed coefficient: the independent exact full precision inverse and 1240-minor replay is in the [full-dimensional band proof](full_dimension_rational_band_fixed_source_obstruction.md).
2. Here the additional fixed actual x=y=z=w=1 full-axis Beta replay evaluates the complete old signed sum and both integrals, reducing √a times the normalized result to 702196 mod 1000003 and 310011 mod 1000033. The excluded common scalar is C_1=2π/3 at g0=1 and the fixed kernel orientation normalization. The code uses degree≤11 proved above, certifies all four extra residue-independent interpolation rows, and applies analytic Beta/cube moments exactly. Runtime about 4s; `PYTHONPATH=code`, SymPy and Python (run from the repository root).

Source: [`replay_unrestricted_widths_n10.py`](replay_unrestricted_widths_n10.py).

3. Exact old active+return rank and residual positive span:
Source: [`replay_unrestricted_widths_active_rank.py`](replay_unrestricted_widths_active_rank.py).

4. Exact positive L0=L1 collision:
Source: [`replay_unrestricted_widths_contour_collision.py`](replay_unrestricted_widths_contour_collision.py).
