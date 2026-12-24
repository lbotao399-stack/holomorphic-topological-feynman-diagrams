# Comparable moderate/high crossing, down to count ratio two

For all integers 40≤r≤399 and s≥max(400,2r), the two fixed-exterior upper positive-source branches have one transverse crossing in their common domain in g∈(.2,.5). The genuinely new pairs include 200≤r≤399 with 2r≤s<4r. Ratios below two are not characterized.

Use t=1/r, y=1/g, w=xi/r, h=w+y, z=z_H. On the full moderate t interval [1/399,1/40], exact Bernstein gives P_r(.005)>0 and G_r(w=3,y=2)<0. The first places the lower pure sign change below .005. The second puts the upper raw root at y=2 strictly below 3r once its positive existence has been identified.

The new root-conditioned barrier is
  H(t,z+10t,z+8t)>0.
The checker substitutes the exact limiting root relation for A7, multiplies by z^7, verifies the constant term cancels identically, and divides by t. Tensor Bernstein over the single moderate t interval and 32 rational z cells gives a positive exact lower control exceeding 33,580,693 in this normalization. This is positivity at y=z+8/r and raw source xi=2, so the moderate upper root there has w>2/r>.005. The existing reflected score argument gives −2r<partial_y xi_r<0 whenever the upper root remains above the divider .005. Continued towards smaller y, it cannot hit the divider (its slope points upward as y decreases). Thus the moderate branch is positive with this slope on the whole [2,z+8/r]. The earlier fixed-gauge proof is not needed to establish this barrier.

From the accepted count-400 implicit continuation and previous high axis certificate, y_H(s)<z+16/s and xi_s(2)>s(3.63151−2/25−2). The new separate exact high-box Bernstein test gives H_y≤0 throughout that implicit chart (maximum upper control exactly zero) and H_h<0 was already certified there. Hence h_y=−H_y/H_h≤0 and the high raw slope obeys partial_y xi_s≤−s. For s≥2r and s≥400, the high entry occurs below z+8/r, strictly inside the moderate positive interval. At y=2 the high raw value exceeds 1.55151s≥3.10302r>3r; at the high entry it is zero while the moderate root is positive. The raw difference is strictly decreasing throughout this common positive domain since its slopes satisfy partial_y(xi_s−xi_r)<−s+2r≤0. This proves uniqueness and transversality. Higher y are excluded from the common positive domain by the physical high-axis phase.

Replay: PYTHONDONTWRITEBYTECODE=1 python3 check.py | cmp witness.log -
Standard library only, same pinned affine JSON; no raw data, moment build, or quadrature.
