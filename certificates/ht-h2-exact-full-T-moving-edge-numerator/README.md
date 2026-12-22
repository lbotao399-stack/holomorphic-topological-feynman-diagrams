# Signed full-T compact edge numerator: an exact off-center degree-six ray

Use a=i+w with w=i/100, T=−i ε(1+w²)=−9999 i ε/10000, b=(T−a)/(1+a) and the real split coordinates. The moving edge is x=z=0, y=y0=−T/(a−T) in (0,1); write I for the local ideal (x,z,y−y0). The two stars vanish there. The finite-detuning compact numerator is reconstructed from the complete 15,842 signed source rows, not the T=0 specialization. A row uses factors (a x,b y,z,a(1−x),b(1−y),1−z,U,V) to exponents (i,j,k,l,m,n,p,q) and angular index (r,s). Every row therefore vanishes to order at least i+k+p+q, as long as its angular factors are finite, and the exact structural minimum is six (48 rows). On this fixed imaginary ray the elementary angular recurrence involves integrals of (1+t²/T)^(−j), 0≤t≤1, so there is no real denominator zero for ε>0. Their regular and shared Euler-master parts are bounded uniformly on compact positive ε intervals, not necessarily through ε=0. Multiplication by a common source normalization nonzero at fixed positive ε does not change local order.

To isolate one actual homogeneous coefficient, take the fixed direction x=0, y=y0 with z varying. Only rows i=0 and k+p+q=6 can contribute. U is exactly b y0 z and V exactly V_z z with V_z=−a−b(1−y0)=−a²/(1+a). Contributions of the factors vanishing in z already total degree six; hence replace all nonvanishing linear factors by their center values. The contributing angular groups are exactly (4,0),(4,1),(4,2). For each, the analytic reduction decomposes its exact angular coefficient into A_rs+B_rs times a shared Euler integral: for I_j=∫₀¹(1+t²/T)^(−j)dt use I_1 as the master and
I_j=[(1+1/T)^(1−j)+(2j−3)I_(j−1)]/[2(j−1)] for j≥2,
while j≤0 is a finite binomial integral. This recurrence follows by integrating the derivative of t(1+t²/T)^(1−j). No conversion to a separately factored principal half-power is used or needed because the total coefficient of I_1 cancels exactly.

The reduced rational z^6 coefficient is exactly ε^11 K(ε+10000 i/9999), with a nonzero Gaussian rational K specified in the checker and Re K<0. The shared Euler-master coefficient is identically zero. Thus the complete compact numerator has exact local vanishing order six for every fixed ε>0 on w=i/100. For this specific compact source coefficient the ε scaling is exactly order eleven as ε→0. This does not estimate the singular two-star quotient, a matched Hadamard integral, or its joint dependence on all w. In particular the compact source evidence does not by itself give a singular coefficient after normal integration.


## Portable source and replay

The complete 15,842-row source is supplied as the plain mathematical table `full_T_signed_rows.tsv.gz` (gzip SHA-256 5ed92d8a04481d14529d151eae76db2fc2b5fb9e086146d40bbef6502fd8b913; decompressed SHA-256 9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75). The table derives from the exact full-detuning compact source grouping, not from the T=0 coefficient. It contains only literal integer rows. The following independently checks the structural minimum, projects the 48 degree-six rows, and reconstructs the symbolic coefficient:

    gzip -dc full_T_signed_rows.tsv.gz > full_T_signed_rows.tsv
    python3 project_degree_six.py full_T_signed_rows.tsv projected.tsv
    cmp projected.tsv degree_six_rows.tsv
    python3 edge_degree_six_replay.py full_T_signed_rows.tsv

A quick check can use `python3 edge_degree_six_replay.py degree_six_rows.tsv` directly. It verifies the symbolic coefficient on the authenticated 48-row projection; the completeness and absence of lower-order rows are rechecked by full mode or the projector. Both modes require SymPy and use no nonliteral archive, network or numerical quadrature. The [moving edge geometry note](../ht-h2-prescribed-matched-test-support/COMPLEX_MOVING_EDGE_OBSTRUCTION.md) explains why this local coefficient is not an off-real matched integral.
