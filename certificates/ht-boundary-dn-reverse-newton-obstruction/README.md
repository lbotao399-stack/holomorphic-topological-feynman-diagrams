# Actual j=20 mode rules out the all-order reversed Newton strengthening

Use the same native degree-d Bernstein vector b_k for rho_j/(1-X)^(j+2), d=j+1, with reverse minor D(r)=b_(d-1-r)^2-b_(d-2-r)b_(d-r). Set M_s=Delta^s D(0). The elementary identity
  M_s+M_(s+1)=Delta^s D(1)
has no dependence on the terminal residue a_d of rho_j: a_d only changes b_d, hence only D(0), and cancels on the left. A negative right side is therefore a precise empty-interval obstruction for the odd/even adjacent terminal constraints, regardless of adjustment of a_d.

For actual j=20 (d=21) the exact replay gives
  Delta^18 D(1) = -32040850701754195445884457/1642358803592497800884932201938944000 < 0,
  M18 = 338329405434041363560739/190971953906104395451736302551040000 > 0,
  M19 = -4598747840590388312171949/216099842577960236958543710781440000 < 0.
Consequently the strong finite-difference target cannot hold for all j. Even keeping all earlier residues fixed and replacing a_d arbitrarily cannot make both top differences positive. The replay separately verifies that all native b_k and all adjacent minors D(r) themselves are strictly positive at j=20. Thus the weaker ULC criterion remains viable, and the established regional Bernstein/TP3 one-peak theorem for this very mode is unaffected.

The exact replay needs only a_0,...,a_d, since binom(d,k)b_k=sum_(i<=k) a_i binom(2d+1-i,k-i); this allows a cold short run without computing higher residue coefficients. Native factor divisibility for j=20 is separately verified in the j=9 through 20 regional replay. Run: node ht-dn-mode-twenty-reverse-Newton-obstruction.js 20 20.
