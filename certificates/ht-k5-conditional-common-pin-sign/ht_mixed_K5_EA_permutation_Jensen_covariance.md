# Exact permutation Jensen/covariance route on the entire physical owner

This is a new exact route for the original physical E−A regular comparison, not a transfer of the narrow bisector wedge. It neither assumes every placement has a positive score nor changes any numerical endpoint.

For every labeled configuration write t_i,s_i for the actual Fermi coordinates. Let D_i be the true hyperbolic length of the edge opposite site i and d_i its axial gap magnitude. After anchor reflection and y/u parity averaging, keeping i as the distinguished site, the actual E−A score is U_i=E_i−A_i with E_i=cosh(3d_i/2) and
 A_i=cosh[s_i−(s_j+s_l)/2] cosh(s_j−s_l).
Use one physical positive reference density invariant under all site permutations: each site's centered power on P0P3 is 5/4, its P5 power is one, the fixed physical overall normalization and actual exp(−(k+1)L) retained. The only per-assignment positive weight then is sqrt(2) B_i, with
 B_i= sqrt(cosh t_i) f_k(D_i),   f_k(D)=exp(D/2) J_k(exp(−2D)).
Indeed changing the distinguished site's power 5/4 to 1 gives (P0P3)^(-1/4)=sqrt(2) sqrt(cosh t_i); the actual half-edge compensation is exactly f_k(D_i). Averaging over the three distinguished assignments (the remaining two sites are interchangeable in the centered representation) represents the full original signed E−A integrand as sqrt(2)·sum_i B_i U_i/3 against this reference. This is a same-owner exact orbit rewriting, not a bounded placement substitution.

## Jensen deficit plus one exact covariance

For either of the two cosh terms in A_i's product-to-sum formula, e.g.
 cosh(s_i+s_j/2−3s_l/2),
the argument is the 2/3,1/3 convex combination of (3/2)(s_i−s_l) and (3/2)(s_j−s_l). Apply convexity and average the two branches:
 A_i≤Ebar=(E_i+E_j+E_l)/3.
Since cosh''≥1, the exact deficit C_i=Ebar−A_i also satisfies
 C_i≥[(s_i−s_j)^2+(s_i−s_l)^2]/8.
Consequently the exact orbit relation is
 sum_i B_i U_i = sum_i B_i C_i + (1/3)sum_(i<j)(B_i−B_j)(E_i−E_j).
The first term is always positive off axial equality. The ONLY potentially negative part is the covariance of the actual site-and-beta coefficients against opposite axial separations. In particular positive regular A−E contributions can occur only on discordant pairs. When all t_i equal, B and E are co-monotone, hence the full permutation-averaged E−A score is nonnegative for all axial separations, not just a separated wedge.

## A sharp gap-selective necessity for any discordant pair

For d_i≥d_j compare the two true lengths via the common endpoint l. Reference D_i=h(t_j,t_l,d_i), while D_j=h(t_i,t_l,d_j). At fixed axial gap, changing one transverse height costs at most |t_i−t_j| by the exact metric dt²+cosh²(t)ds². At fixed heights
 cosh h(t_j,t_l,z)=cosh t_j cosh t_l cosh z−sinh t_j sinh t_l.
Its derivative is at least tanh(z/2): bound sinh h by cosh h and |tanh t_j tanh t_l|≤1. Therefore the gain from increasing the axial gap d_j to d_i at these reference heights is at least 2 log[cosh(d_i/2)/cosh(d_j/2)]. With exact log f_k slope between 1/2 and k+1, and |(log cosh t)'|≤1, this implies
 B_i/B_j≥exp(G_ij−(k+3/2)|t_i−t_j|),
 G_ij=log[cosh(d_i/2)/cosh(d_j/2)]≥0.
If the two reference heights have the same sign, the derivative lower is actually tanh z, replacing G_ij by (1/2)log[cosh d_i/cosh d_j]. In particular no discordance whatsoever is possible where G_ij≥(k+3/2)|t_i−t_j|. This estimate depends on pair height contrast, not the absolute wall heights or any worst common-center derivative. The exact negative covariance component for this ordered pair is at most
 B_j (E_i−E_j) [1−exp(G_ij−(k+3/2)|t_i−t_j|)]_+ .
Use the pointwise actual covariance term if tighter.

Thus the regular upper can be bounded by integrating the discordance charges MINUS the nonnegative Jensen deficit against the one same positive carrier. Alternatively cap the positive part by the positive part of that difference. The mask and all signs arise AFTER the exact permutation average and are intrinsically compatible with the Haar owner; no unrelated positive mode cap is debited. This provides a globally exhaustive, contrast-dependent analytic reorganization. No quantitative full-domain estimate for the charged covariance or for a resulting improved endpoint is yet claimed.
