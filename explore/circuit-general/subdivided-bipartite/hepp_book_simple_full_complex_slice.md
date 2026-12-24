# A nonzero book graph: simple exact full value despite an undeformed geometrically simple genus-four slice

## Completed graph and global calculation

Take two common terminals 0,h, a shared link 0→h, and n paths 0→i→h with distinct outer vertices i=1,…,n. This is the book graph, also the cone over a star. Assume n even, H=T=1, no extra current word, zero real momentum/displacement, and any balanced holomorphic sources; let λ_i be the source at vertex i. Our edge order is [all first path halves, shared link, all second halves]. In this convention the original **completed** raw kernel is exactly

    [π^(n/2)/(n+1)] product_{i=1}^n λ_i.

It is an independent direct derivation of the book evaluation; the key comparison below does not claim priority for this closed form.

Fix the gauge resistance of the shared link to 1. Use total resistance s_i for path i and first-half fraction r_i. Orient the n cycles as path i followed by reverse shared link, so M=diag(s_i)+11ᵀ. Set A=1+Σ_i 1/s_i and U=A∏s_i. For i≠j, (M⁻¹)_ij=−1/(A s_i s_j). Consequently each Pfaffian entry of −dM M⁻¹dM/2 has coefficient +1/(2 A s_i s_j) on ds_i∧ds_j. In the Pfaffian expansion the sign from pairing the row and column labels is canceled by reordering the time wedges; all (n−1)!! pairings contribute equally. Thus the topological current-fiber factor has coefficient (n−1)!!/(2^(n/2) A^(n/2) √U ∏s_i) on ds₁∧…∧ds_n.

Kirchhoff at the inserted host gives y_(i,h)−y_(0,i)=λ_i. At fixed totals, C diag(y)dt has coefficient −s_i λ_i dr_i in its i-th row, so M dη has +s_i λ_i dr_i. Hence the surviving split-fraction part of dη^n supplies ∏(s_i λ_i)/U. The orientation of [s_i all, r_i all] in the inherited free-edge chart [first halves all, second halves all] is positive: each 2×2 block has determinant −s_i and n is even, while passing from grouped to interleaved row and column order cancels the two permutation signs. The projective gauge coordinate has even index n. Taken together the full integral, with r-integrations equal to unity, is

    (n−1)!! / 2^(n/2) * (product λ_i)
      * ∫_(s_i>0) (product s_i^(−3/2) ds_i) / A^((n+3)/2).

With x_i=1/s_i the positive integral is the multivariate beta integral π^(n/2) Γ(3/2)/Γ((n+3)/2), absolutely convergent. Using Γ(3/2)/Γ((n+3)/2)=2^(n/2)/(n+1)!! proves the claimed coefficient. In particular n=8 gives 10 ζ(4) times the product of sources, a familiar even zeta despite the slice below.

## Original fixed-current slices of the very same graphs

Choose the unsourced terminal h as the varying vertex, not as the projective gauge link. Use edge 01 as gauge, φ_i=i² on peripherals i=0,…,n, positive integer resistances at pin 8321, and the weighted-mean potential at h to give zero source there. All currents and all λ_i at outer vertices are nonzero. These are actual undeformed positive reference times; h is degree d=n+1 and its current-fiber determinant has degree n−1 by the same exact rank and pole analysis as hepp_rank5_elliptic_fiber.md. The attached replay finds a genuine second-kind de Rham residual of the complete Pfaffian coefficient:

| n | Slice genus | Signed terms | Hermite base→augmented rank at p=10007 |
|---:|---:|---:|---:|
| 4 | 1 | 16 | 4→5 |
| 6 | 2 | 64 | 11→12 |
| 8 | 3 | 256 | 22→23 |
| 10 | 4 | 1024 | 37→38 |

All bounds and absence of logarithmic residues follow from the general odd determinant degree argument in hepp_cone_path_hyperelliptic.md. An independent complete exterior-algebra Pfaffian value checks the forest expansion for each case. In genera 2,3,4 the fixed sample Jacobians are geometrically simple by exact good-reduction counts and irreducible Frobenius root-ratio results. Respectively the good primes are 41,43,37; the point count tuples are (29,1705), (41,1853,79493) and (34,1432,50794,1875664). The standalone prints the exact Frobenius polynomials and verifies their cyclotomic ratio test. Thus their nontrivial slice differential classes cannot be explained as elliptic pullbacks or via elliptic second-kind correspondences.

For n=8, the pinned outer-source product is −80129311311209144307129276061361/41107279679138377730160 and φ_h=6763/257, so the very same graph has both the geometrically simple genus-three class and the exact explicit nonzero completed value 10 ζ(4) times that rational. This is a positive demonstration that high-genus current-coordinate geometry need not survive completion, not a suggestion that all original graphs reduce to even zetas. It says nothing about irrationality of odd zeta values.

Replay: python hepp_book_simple_full_complex_slice.py d, with d=5,7,9,11 and n=d−1. The default small degree is 7.

In the same book examples the first physical one-dimensional integration itself is rigorously nonzero, not merely its differential class. The independent rational replay hepp_book_actual_interval.py reconstructs U and P over Q, fixes the interval from neighboring physical potentials, and supplies outward exact rational enclosures from 1,024 equal subintervals of the normalized physical q coordinate by Horner ranges and integer square-root bounds. In loop orders 4,6,8,10 respectively the physical q intervals are (1,4), (9,16), (25,36), (25,36), and the enclosing decimal ranges rounded outward are [1.35691e−5,1.38055e−5], [−1.47757e−10,−1.46762e−10], [4.37489e−14,4.62612e−14], [−1.01635e−19,−9.35413e−20] in the chosen ordered potential-coefficient sign convention. The eight-loop example thus has a nonvanishing actual intermediate physical subintegration and a nonzero final even-zeta value, despite its geometrically simple genus-three de Rham differential in that intermediate coordinate.

## Global closure for every finite polynomial current word

The same integration removes higher arithmetic complexity for all finite ordinary current words on this book graph, not just the unmarked example. Define x_i=1/s_i, γ₀=1/(1+Σx_i), and γ_i=x_i γ₀ for i≥1. Under the positive measure appearing in the bare calculation, the split fractions r_i are independent uniform variables and γ is independently Dirichlet(3/2,1/2,…,1/2) on the n-simplex. This follows directly from the x-to-γ Jacobian γ₀^(−n−1). Write D=λ₀+Σ_i λ_i(1−r_i), where λ₀ is the injection at terminal 0. The original oriented currents along the shared link and the first and second halves are, respectively,

    y_shared = γ₀ D,
    y_first,i = γ_i D − λ_i(1−r_i),
    y_second,i = γ_i D + λ_i r_i.

These follow from y_second−y_first=λ_i and the terminal voltage identity, followed by Kirchhoff at 0. They are polynomials in the integration variables, with no extra denominator. Thus compute any word by substituting those expressions, expanding, and applying the exact normalized moment rule

    E[ (product γ_i^a_i) (product r_i^b_i (1-r_i)^c_i) ]
       = (3/2)_(a_0) * product_(i≥1)(1/2)_(a_i)
           / ((n+3)/2)_(sum a_i)
         * product_i b_i! c_i! / (b_i+c_i+1)!.

Here (a)_k is the rising factorial. Multiplication by the original bare coefficient gives the full answer, including its vanishing at some sources where the normalized measure remains well defined independently. Hence for every finite ordinary word the completed kernel is π^(n/2) times a rational polynomial in the injections. For example, with m=λ₀+(Σ_i λ_i)/2, the normalized shared-current moments are 3m/(n+3) and 15[m²+Σ_i λ_i²/12]/[(n+3)(n+5)]. The standalone hepp_book_marked_dirichlet.py checks 32 independent grounded-Laplacian configurations and the symbolic first and second marked moments across n=2,4,6,8. An arbitrary word can enrich the same original local hyperelliptic slice, but the global coefficient stays in this fixed elementary arithmetic class.
