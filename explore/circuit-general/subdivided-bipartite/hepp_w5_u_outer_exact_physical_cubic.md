# Exact U-axis cubic in the signed six-loop graph

Let U=(2,0,0,0,-2) be the doubled rim slope of the W5 reduction, between the fixed signed bases (2,-2,3,-2,4) and (4,-2,3,-2,2). In the original balanced source convention this is slope (0,1,0,0,0,-1,0,0). Its physical cubic coefficient is
\[
 P(U)=\frac{4336}{10395}\pi^3-\frac{2549}{138600}\pi^5-\frac{179}{73920}\pi^7.
\]
The W5 contribution in π³ times (1,ζ(2),ζ(4),ζ(6)) is (2153/3465,−97637/415800,−537/2464,0). The W4 contribution in (π³,π⁵) is (−193/945,941/45360). Its raw signed M7 was separately evaluated and checked against the +2/3 normalization. These are physical sums in the same convention as the [diagonal line](hepp_w5_source_cubic_exact_physical.md) and [orthogonal cubic](hepp_w5_orthogonal_exact_physical_cubic.md).

Two reconstructions agree. The degree bound and endpoint multiplicity-four theorem give a 21-mode fit, with exact holdouts 21,22. An independent streaming endpoint sum gives the simple residue −468027/536870912 over 47,096 colliding terms in 769,528 states. This pins one more Taylor coefficient. An independent CRT interpolation and Laurent/Hurwitz sum then use 20 fits, holdouts 20,21,22, and agree with the other exact sum in y. That proof does not rely on symmetry between U and V. The numerator hash is 931135724c7cea0c07d4d0d009ef3fea3660dba3d5ff5e01ca0cd91f46bb9064.

Run the [CRT replay](hepp_w5_uv_bundle_crt_replay.py) with the [compact receipt](hepp_w5_u_outer_cubic_compact_receipt.json), the existing core modules on the Python path, and these pinned bundle and archive identities:
```sh
PYTHONPATH=../cores python hepp_w5_uv_bundle_crt_replay.py u hepp_w5_u_outer_cubic_compact_receipt.json \
  --sha256 e3eb998fe98f12aa6e3a29e86ddcb89c9772107a0c5490c236cd46eca253751b \
  --bundle-sha256 f2af1a86ed5c3fcf7830ba4a2967e604fa0d8ee355caef9e04dd12c5a386feb0
```
The remaining V probe and the linear coefficient orthogonal to the original diagonal line are not included in this result.
