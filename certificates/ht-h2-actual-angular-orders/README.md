# Weighted angular finite part at the imaginary-detuning joint edge

Fix -1<v<1 and epsilon>0. Set A=1+v, E=epsilon(1-v²), a=iA, b=-i(A+E)/(1+iA), and t=E/(A+E). In the split cube put s=y-t, X=(x,z,s), and write X=r omega for r>0 and omega on the inward spherical quadrant x,z>=0. For U=abxy+axz+byz and V=U(1-x,1-y,1-z),
```
U = by(ax+z)+axz,
Re V = A(A+E)(1-y)(z-x)/(1+A²),
V(x,x,y) = i(1-x)[(A+E)s-Ax].
```
The first identity and the real-linear invertibility of (x,z) -> ax+z show that U/r has uniformly simple normal zeros precisely at the two poles x=z=0 for sufficiently small r. The next two identities show that V/r has a uniformly simple normal zero at the fixed angular direction proportional to (1,1,A/(A+E)). Their zero sets are disjoint. Uniform comparability to angular distance in neighborhoods follows by continuity of the invertible real normal Jacobians and the exact zero sets; away from those neighborhoods, compactness bounds both away from zero. All r derivatives of the scaled stars are O(distance) near their respective zeros, since the zeros are fixed in angular coordinates and the scaled stars are polynomial in r.

Let W be a bounded measurable angular multiplier vanishing as O(distance^beta) at all three directions, with beta>7/2. Choose initial angular phase values for the two leading scaled stars off the zero set and continue them radially using the analytic log of the ratio to the leading value. The ratio is 1+O(r) uniformly by the preceding bounds. Consequently every fixed radial derivative of the resulting inverse powers is dominated by a constant times distance^(-11/2) near the relevant zero. The weighted majorant is locally integrable: polar integration on a two-dimensional angular patch gives exponent beta-11/2+1>-1. This estimate does not require smoothness of W. The exponent is sharp as an absolute majorant for a nonvanishing numerator and weight comparable to distance^beta on an open angular wedge; it need not be sharp for the actual signed numerator without a separate angular vanishing-order computation.

The exact numerator begins at radial degree six, so multiplying by r² Jacobian and the two star powers produces an r^-3 expansion. For a Cartesian C^{2,alpha} test (alpha>0), its radial quadratic Taylor remainder is O(r^{2+alpha}) uniformly in omega, making the subtracted remainder O(r^{alpha-1}) after angular integration. Thus the weighted full-angular, radial-transport finite part exists, with the same radial degree-two subtraction and log-scale dependence as the compact cone theorem. The angular multiplier is not asserted to be a Cartesian test at the vertex. The result does not establish the unweighted finite part, the fresh-principal prescription with moving cut, or equality with a physical contour. Those are distinct: radial transport avoids angular phase jumps by construction, but unweighted angular singularities require cancellations, extra subtraction, or a different contour.

## Exact actual angular improvements and obstruction

The full literal row support has min(i+k+p)=5. In the row convention the eight monomial entries are ax, by, z, a(1-x), b(1-y), 1-z, U, V. Near a U pole the first, third and seventh entries divided by r vanish to first angular order, so the actual scaled numerator and each finite-order radial derivative vanish at least to order five. The leading 48 rows all have q=0 and i+k+p=6; the leading polynomial is independent of s and has exact order six at the U poles by its known nonzero z^6 term. No angular weight is required at these poles.

At A=1, E=1/2, the V ray has x=z and s=2x/3. Set x=z=1 in the homogeneous degree-six polynomial before unit-vector normalization. The two independent algebraic coefficients are
```
P = -22241/738017280 - (22189/246005760)i
Q = -1/212992 + (79/638976)i
-P/Q = 173069/240625 - (195674/721875)i .
```
The master multiplies Q in the combination P+Q M, with M the integral of (1+u^2/T)^(-1/2) from 0 to 1, T=-i/2 and the germ equal to 1 at u=0. Its expression is sqrt(T) asinh(1/sqrt(T)) with compatible branches. The exponential of the corresponding asinh is a nonzero algebraic solution of w-w^(-1)=2/sqrt(T) and is not 1. Hence asinh is nonzero and is transcendental by the Hermite–Lindemann theorem; so is M. Equivalent compatible logarithm branches cannot turn the master into the proposed algebraic cancellation value. The actual projected numerator thus has order zero on the V ray at the anchor. This persists for all sufficiently small positive radii at the same anchor by the exact radial expansion. The ordinary absolute angular integral diverges at each of those fixed radii; the weight threshold beta>7/2 is necessary for weights comparable to distance^beta on a wedge and sufficient. No universal V-ray numerator order at other parameters is asserted.

Replay (Python with SymPy):
```sh
python ht-h2-actual-angular-orders-replay.py \
  ht-h2-full-T-edge-degree-six-rows-2026-12-22.tsv \
  ht-h2-full-T-edge-signed-rows-2026-12-22.tsv
```
The replay pins both literal hashes.

## Intrinsic normal extension and branch limitation

Take Z=V/r as the complex normal coordinate near the V ray, including the angular Jacobian in the test density. On a fixed radial slit consider |Z|^lambda Z^(-11/2), with the chosen branch germ. For Re lambda>7/2 this defines a locally integrable distribution. Subtracting the Cartesian Taylor polynomial through transverse degree three and explicitly integrating its monomials continues the family through lambda=0: possible simple poles are lambda=7/2-k with nonnegative integer k, never zero. A C^4 test suffices for that finite subtraction; C^{3,alpha} with alpha>1/2 also suffices. The value at zero is homogeneous of degree -11/2 in Z. Any two homogeneous extensions differ by a point-supported distribution, which is impossible at this degree because derivatives of delta in two dimensions have degrees -2-k. It is therefore independent of auxiliary cutoff choices in the meromorphic continuation and natural under coordinate descriptions using the same intrinsic Z and transformed test density. Rotation and positive dilation are equivariances with the corresponding transported slit/phase.

This does not identify contours with distinct branches. After a fresh principal reset versus transport, the two power germs differ by a sign on the open wedge swept by the slit. Their difference is already an ordinary nonzero function off the zero, and cannot be repaired by any combination of delta derivatives. Once around the zero gives multiplier -1. Thus a normal extension for one chosen branch is not a contour-independent physical prescription.

## Compatibility of independent radial and exact-normal regulators

In a small angular patch about the V ray, the real angular coordinates may be replaced by the exact Z=V/r at each radius. Use a compact smooth cutoff in this product chart, a smooth Cartesian test, and a transported logarithm on a fixed slit in Z. The other star U/r is nonzero on the patch, and its chosen factor, the numerator divided by r^6, and the angular Jacobian define a smooth density in (r,Z) to r=0. The same statement applies to localization by a smooth partition of unity pulled into this chart. Write this density as B(r,Z).

The integral of r^(sigma-3) |Z|^lambda Z^(-11/2) B(r,Z) starts in Re sigma>2, Re lambda>7/2. Separate Taylor subtractions at r=0 and Z=0 give a tensor meromorphic continuation: integer radial jets of degree j can create only simple poles sigma=2-j, and normal jets of degree k can create only simple poles lambda=7/2-k. Products can occur where these lines intersect; no oblique lines occur for the independent regulators. To see this without interchanging singular integrals, cut off both jets at the origins and apply the two commuting Taylor projectors to B. The component with both remainders is holomorphic on larger strips by separate bounds; the components with either jet integrate the corresponding monomials explicitly, and the component with both jets is a finite sum of products. Increasing truncation gives the same continuation by equality on the absolutely convergent domain.

Near (sigma,lambda)=(0,0), write the germ R(lambda)/sigma+H(sigma,lambda), with both functions holomorphic in their arguments. R is the normal angular distribution applied to the coefficient of r^2 in B. Since lambda=0 is not an angular pole, applying the angular continuation at zero commutes with taking the radial finite part in sigma. This is local on the chosen transported branch and fixed blow-up chart.

Replacing |Z|^lambda by |V|^lambda multiplies the integrand by r^lambda. The new germ is R(lambda)/(sigma+lambda)+H(sigma+lambda,lambda), so the diagonal divisor is a coordinate change of the radial pole. Setting sigma=0 first and taking the lambda finite part gives H(0,0)+R'(0), instead of H(0,0) from independent angular-first evaluation. This formula does not claim R'(0) is nonzero for any prescribed physical test. As a local functional it need not vanish: choose B with coefficient r^2 supported in a small off-zero angular patch where |Z| is not 1, so R'(0) acts by the ordinary nonzero kernel log|Z| Z^(-11/2). Thus scheme independence is not automatic. No full angular covering, fresh principal branch, or physical contour matching is established here.


Repository replay: the two pinned inputs are in the sibling [full numerator certificate](../ht-h2-exact-full-T-moving-edge-numerator/README.md). Pass `../ht-h2-exact-full-T-moving-edge-numerator/degree_six_rows.tsv` as first argument and the plain TSV produced by decompressing its `full_T_signed_rows.tsv.gz` as the second. The literal byte hashes are checked by the replay; input filenames are not semantically significant. Independent replay passed both symbolic edge identities and the actual row/anchor checks.
