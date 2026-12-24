# Uniform complex scaled-edge profile with its exact first correction

For every finite Y>=0, the actual native polynomial satisfies
  g_j(1-y/j)/g_j(1)=1+4y/j+O_Y(j^(-2))    uniformly on |y|<=Y.
The assertion includes the full complex disk, not just the earlier real interval or narrow wedge. Fixed y derivatives can also be taken on compact disks by Cauchy. This is local at the scaled right edge; it supplies no global native curvature or full-mode Gaussian unimodality theorem.

## 1. Exact generator and uniform coefficient expansion

Use the exact Catalan generator from the adjoining derivation:
  G_n(z)=chi(z)^(n+1/2)(1-z)^(-5/2)(1-z^2)^(-1),
  chi(z)=2/(1+sqrt(1-z^2)).
Write s=z^2 and w=j^2/n. Fix W>0, and work uniformly on 0<|w|<=W (the formulas extend at w=0 by the value at infinity). This region includes arbitrarily directed complex n and avoids the finite negative-real poles for sufficiently large j. The exact generator and its finite coefficient polynomials remove any beta contour restrictions on n.

The first phase coefficients and even amplitude are
  log chi(sqrt(s))=s/4 + 3s^2/32 + 5s^3/96 + O(s^4),
  chi(sqrt(s))^(1/2) ((1-sqrt(s))^(-5/2)+(1+sqrt(s))^(-5/2))/(2(1-s))
    = 1+(11/2)s+O(s^2).
The corresponding odd amplitude after removing one z is 5/2+O(s).
On the coefficient circle |s|=4j/|n|, the even generating function therefore equals
  exp(ns/4 + 3ns^2/32) [1+(11/2)s+(5n/96)s^3+O_W(j^-2)].
The bracket estimate is uniform on this circle: |s|=O_W(j^-1), |ns^3|=O_W(j^-1), and |ns^4|=O_W(j^-2). The quartic-in-z exponential exp(3ns^2/32) is uniformly bounded there. Cauchy with angular averaging of exp(ns/4) now bounds the extracted error by O_W(j^-2) times (|n|/4)^j/j!, using int exp(j cos theta) dtheta=O(e^j/sqrt(j)) and Stirling. This avoids a lossy maximum-only coefficient bound. The same argument applies at the adjacent degree j-1.

Let lambda=3w/2. The leading even model coefficient divided by (n/4)^j/j! is
  sum_(ell=0)^floor(j/2) lambda^ell/ell! * (j)_(2ell falling)/j^(2ell)
   = exp(lambda)[1-(2lambda^2+lambda)/j+O_W(j^-2)].
For 2ell<=j the falling product has expansion
  1-ell(2ell-1)/j + error bounded by C ell^4/j^2.
This bound follows from the first two Bonferroni terms for the product of factors (1-i/j) in [0,1]. The terms beyond floor(j/2) in the resulting infinite exponential series and its polynomially weighted versions are factorially small uniformly for bounded lambda. The coefficient shift from (11/2)s contributes exp(lambda)*22w/j+O_W(j^-2), and that from (5n/96)s^3 contributes exp(lambda)*(10/3)w^2/j+O_W(j^-2), all in the same normalization. For these two shifts only the zeroth leading sum is needed; shifting j by one or three changes the bounded-lambda falling sum by O_W(j^-1). Therefore
  B_(2j)(n) / [(n/4)^j/j!] =
    exp(3w/2) [1+((41/2)w-(7/6)w^2)/j+O_W(j^-2)].

For the two odd evaluations the constant odd amplitude 5/2 and the preceding leading estimate at j and j-1 give, after including the normalized formal Dirichlet moment factors,
  (E L^(2j+1))/(E L^(2j)) = 5w/j+O_W(j^-2),
  (E L^(2j-1))/(E L^(2j)) = 5+O_W(j^-1).
Explicitly B_(2j+1)/B_(2j)=5/2+O_W(j^-1) and B_(2j-1)/B_(2j)=(5/2)(4j/n)(1+O_W(j^-1)). The moment multipliers for these ratios are (2j+1)/(n+2j+5) and (n+2j+4)/(2j), respectively. The uniform even coefficient does not vanish for sufficiently large j at bounded w.

## 2. Restore the true moment and reference beta normalization

The exact Dirichlet denominator expansion is
  (n+5)_(2j)/n^(2j)
    = exp(2w)[1+(9w-(4/3)w^2)/j+O_W(j^-2)].
Indeed the sum of its offsets is 2j^2+9j, the leading term of their squares is (8/3)j^3, and higher log contributions are O_W(j^-2). Combining its inverse with the even coefficient gives
  E L^(2j) =
   (2j)!/(4^j j! n^j) exp(-w/2)
   [1+((23/2)w+w^2/6)/j+O_W(j^-2)].

The native moment formula has bracket
  (n+5)(E L^(2j)-E L^(2j+1))
    -2j(E L^(2j-1)-2 E L^(2j)+E L^(2j+1)).
After factoring (n+5)E L^(2j), its additional first correction is -5w/j-6w/j=-11w/j. The prefactor (n+5)/(n+1)_4=n^-3[1+O_W(j^-2)] gives no first correction. Hence with A_j=g_j(1)(j+2)!=(48/5)(2j)!/(4^j j!),
  M_j(n)/(A_j n^(-j-3)) =
    exp(-w/2)[1+(w/2+w^2/6)/j+O_W(j^-2)].

For the reference moment M_ref(n)=A_j/(n+1)_(j+3), the sum of offsets is j^2/2+7j/2+6, and the leading sum of squares is j^3/3. Thus
  M_ref(n)/(A_j n^(-j-3)) =
    exp(-w/2)[1+(-7w/2+w^2/6)/j+O_W(j^-2)].
In particular the quadratic terms cancel exactly in the relative normalization:
  F_j(n):=M_j(n)/M_ref(n)=1+4w/j+O_W(j^-2).
This is now uniform around full complex circles |n|=j^2/W, unlike the previous unrenormalized sector estimate. The analyticity comes from the closed coefficient polynomials, not from extending the real beta contour estimate beyond its domain.

## 3. Finite Newton contour to the complex profile

The exact finite Newton form is
  F_j(n)=1+sum_(r=1)^(j+1) T_r(j)/(n+j+4)_r,
  T_r(j)=(-1)^r (j+3)_r g_j^(r)(1)/[r! g_j(1)].
The exact first slope gives T_1=(8j-3)/2. On |n|=j^2/W its term differs from 4w/j by O_W(j^-2). Thus
  E_j(n):=F_j(n)-1-T_1/(n+j+4)=O_W(j^-2)
on the whole circle. Each r>=2 is recovered by the exact contour integral of E_j(n)(n+j+4)_(r-1)/(2 pi i), since earlier Newton terms give polynomials after multiplication, the matching term has residue one, and later terms decay as O(n^-2). Consequently
  |T_r(j)/[j^r(j+3)_r]|
    <= C_W j^-2 (1/W) [1/W+(2j+4)/j^2]^(r-1).
For any fixed Y, choose W>Y and sum this geometric bound against |y|^r for 2<=r<=j+1; the bound is uniform for large j. The constant and linear terms are exact, giving
  g_j(1-y/j)/g_j(1)=1+[T_1/(j(j+3))]y+O_Y(j^-2)
                   =1+4y/j+O_Y(j^-2).
The respective statements remain valid for all complex y in the fixed compact disk. Uniform control of fixed derivatives follows by applying Cauchy to a slightly larger such disk. No inference is made for X at distances from 1 that are not bounded on this j-scaled coordinate.
