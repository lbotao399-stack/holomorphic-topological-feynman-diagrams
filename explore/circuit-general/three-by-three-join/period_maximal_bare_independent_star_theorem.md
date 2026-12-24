# All maximal bare K3,N scalar inputs at integer dimension

Let q≥2, with three hubs, N independent leaves, no hub edges, and positive integer position powers β<q. The strict one-star lower condition is sum of the three incident β greater than q. The projective dimension sum of the entire graph is q(N+2); hence N≤2q. At maximum N=2q every leaf has incident sum q+1. Conversely any multiset of such triples is strict: a proper subset with one hub and s leaves carries at most (q−1)s, with two hubs at most qs, and with all three hubs exactly (q+1)s<q(s+2) for s<2q. Subsets with no hubs have zero internal power. These inequalities compare with q times subset cardinality minus one, as usual.

The number of labeled hub types is T=binom(q,2). Leaves are permutable and the hubs are distinguished from leaves by degrees 2q and 3. The exact isomorphism count is Burnside:
```
( binom(2q+T−1,T−1)
 +3 [x^(2q)] (1−x)^−f2 (1−x²)^−((T−f2)/2)
 +2 [x^(2q)] (1−x)^−f3 (1−x³)^−((T−f3)/3) ) /6,
f2=floor(q/2), f3=1 if 3 divides q+1, else 0.
```
For q=4 this is 242, with six oriented types (three permutations of (1,1,3) and three of (2,2,1)).

## No coordinate denominators in any maximal-bare leaf

The standard positive integer star recurrence expresses the leaf as R_F(A,B) T(A,B)+R_X X+R_Y Y+R_0, with rational coefficients having possible denominator factors A, B, and discriminant (z−b)^2 only. Here T=F/(z−b). At u+v+w=q+1, the positive Feynman-parameter polynomial has exponent minus one, since the total finite power exceeds q by one. Fix B in (0,1) and let A→0. Put λ1=t, λ0=(1−t)s, λ2=(1−t)(1−s). The factor (1−t) cancels against the simplex Jacobian, leaving denominator
```
t[s+B(1−s)] + A(1−t)s(1−s)
```
and nonnegative numerator t^(v−1)(1−t)^(u+w−2)s^(u−1)(1−s)^(w−1). For t≥1/2 the denominator has a fixed positive lower bound. For t≤1/2 use the lower bound c_B t+(A/2)s(1−s), and integrate t first, bounding t^(v−1) by one. The remaining integrable bound is C_B[1+|log A|+|log s|+|log(1−s)|]. Therefore the whole star grows at most logarithmically along this nonphysical but positive parameter path.

To compare the star formula there, view z,b as the roots with sum 1+A−B and product A. At fixed B the physical region continues through the locus z=b=1−√B in (0,1) to real roots z→0,b→1−B. The dilogarithms and logs in those root variables continue without crossing their fixed branch points, T is regular on their coincidence in that interval by the divided-difference identity, and the positive parameter integral is real analytic for A,B>0. Thus the recurrence identity continues along this path; any discriminant poles in its sum are removable. With Y=log B, the leading logarithmic coefficient of T on the path is Y/(1−B), since F has leading term −Y log A and z−b→−(1−B). If any of the four rational coefficients had an A pole, take the highest pole order r. The coefficient of A^(−r)log A is (Y/(1−B)) times the leading rational coefficient of R_F plus that of R_X; it must vanish as a function of B. Rational independence of log B over Q(B) forces both coefficients zero. The coefficient of A^(−r) is then a rational combination of 1,log B from R_0,R_Y, and forces those two zero as well. This contradicts the chosen pole order. Exchanging fixed hubs proves the same at B=0. Hence the star coefficients can all be written without A or B denominators.

## Arithmetic consequence

In every maximal bare graph the coefficient of F^N in the normalized plane integrand has only powers of z−b in its denominator, with polynomial numerator in A,B. Its iterated coordinate residues in the highest-ray local formula vanish: taking the first residue at z=0 or z=1 with generic b gives zero. Therefore the weight-(2N+1) ordinary component vanishes identically in this whole family. Since N=2q is even, the next-to-top theorem implies its weight-2N component is purely a multiple of B(N,1). The coefficient can be extracted from the F^N rational numerator alone: at initial F^(N−1) log degree one, the diagonal Taylor terms at order one still have polynomial b coefficients and cannot enter the simple-coordinate universal slot. Tangential differentiation of such a polynomial term lowers transcendental grade and cannot contribute at weight 2N.

## Complete q4 eight-star top census: all 242 nonzero

The exact recurrence has denominator (z−b)^4 in each q4 leaf term and polynomial A,B numerators. After spherical normalization the highest F^8 rational coefficient has denominator (z−b)^34 with degree at most 32 in z. Its leaf Γ-factors can be absorbed into integral numerator polynomials. For each numerator monomial A^i B^j, expand the z dependence in powers z^m about the coordinate at zero. In the single-F-derivative diagonal projection, the pre-residue Taylor factor collapses exactly to
```
Σ_{t=0}^m binom(m,t)(−1)^(R−2−t)/(R−1−t)
 = (−1)^(R−2−m) · (R−2−m)! m!/(R−1)!,       R=34,
```
by the elementary beta integral. The remaining simple residue at b=0 of b^(i+m−R+1)(b−1)^j is a single integer binomial. The pole at one is computed by the symmetric expansion in z−1, equivalently exchanging i,j here because R is even. Thus this coefficient census needs no full plane reducer, transcendental table, or numerical test for cancellation.

The exact replay period_q4_maximal_bare_K38_top_census_replay.py enumerates all 242 hub-isomorphism classes, computes the coefficient of B30=B(8,1) and checks the alternate hub choices. Exactly **148 are positive, 94 negative, and none zero**. The complete rational table digest is 77a518145043b294c19bf64bb1b06e54d9a3861e73b682f5e7ea34b95a455594; the script emits the table with --json. It reproduces the three earlier independently integrated H0,H1,H2 coefficients. Under the external numerical Hoffman theorem used elsewhere in the repository, the exact primitive-coordinate certificate for B30 implies that every one of the 242 actual graphs has a nonzero weight-16 primitive leading component. They all lie on the same leading line; this does not claim 242 new independent arithmetic directions or complete lower scalar evaluation for the 239 remaining inputs. The q3 Burnside specialization gives seven graphs, agreeing with the separate q3 complete census.
 

[Exact census replay](period_q4_maximal_bare_K38_top_census_replay.py) with `--json` emits all rational coefficients. A separate cold replay has matched the entire table digest and sign counts.
