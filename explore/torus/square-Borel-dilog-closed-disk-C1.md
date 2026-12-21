# Exact dilogarithm subtraction and a C¹ square Borel remainder up to the disk

Write z=v/R and for each z_*^4=−1 set
A_*=z_*³ Σ_{t=0}³ K_t z_*^t/4,   C_*=z_*³ Σ_{t=0}³ M_t z_*^t/4,
using the proved leading and N⁻² profiles K,M (here the indexed C_* are complex dilog amplitudes, not the real leading short-circle coefficient). Then in |z|<1,
B(Rz)= Σ_{z_*^4=−1} [ A_* /(1−z/z_*) + C_* Li₂(z/z_*) ] + E(z),
where E and its first complex derivative are continuous on the **closed disk**, with E′ modulus O(h log(2/h)) there. In particular along any approach inside the disk the only displayed non-C¹ term of the pole-subtracted response at z_* is C_* (1−z/z_*)log(1−z/z_*) up to a C¹ background (locally, the dilog's higher-order logarithmic remainder is itself C¹). This is a precise inside-disk branch profile, not a proof of continuation of B or E through any arc.

Finite Fourier proof. For N=4h+3+t, the sum Σ_* z_*^(3+t−N)/4 is (−1)^h, and vanishes for other t in {0,1,2,3}. Thus Σ_* C_* Li₂(z/z_*) has exactly the normalized error coefficient s_J M_t/N² for all N≥1 in the appropriate residue classes. Likewise the four fractions give the periodic s_J K_t coefficient, except that the polynomial-over-(1+z⁴) convention in the prior note differs only by a finite polynomial at the beginning of the series. The remaining coefficients are O(N⁻³) by the uniform second-order proof. Hence Σ |N E_N| converges, establishing uniform extension of E and E′ on the closed disk. For |z−w|=h use |z^n−w^n|≤min(2,nh) and split n at 1/h; Σ n⁻² min(2,nh)=O(h log(2/h)). The stated local cusp follows directly from d Li₂(ξ)/dξ=−log(1−ξ)/ξ: subtracting (1−ξ)log(1−ξ) leaves a C¹ function up to ξ=1 within the closed disk. Other roots' individual dilogs are smooth near z_* within the disk because their arguments stay away from 1.

Reality. K,M are real and roots come in conjugate pairs; A_*,C_* conjugate accordingly. Consequently the explicit pole/dilog subtraction and E are both real on the real diameter. The positive real Borel ray reaches v=R with B and its first derivative finite (it is not any z_*), although no statement about continuing beyond v=R follows solely from this representation.
