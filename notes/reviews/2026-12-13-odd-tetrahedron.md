# A square symmetry and infinitely many exceptional odd tetrahedra

For the [half-integral tetrahedron](../../explore/circuit-general/tetrahedral-residue/odd.md) consider powers $(f,a,b,c,h,e)$ on $01,02,03,12,13,23$ with $f$ half-integral, satisfying the strict convergence conditions. There are infinitely many powers with **both** endpoint sums $f+a+b,f+c+h$ above $q$ but with period a positive rational multiple of $\pi$. We give an explicit family, a symmetry of the cubic coefficient, and a separate calculation of that coefficient by three corner residues.

## The square

Put $\nu=q-2$ and $p=2q-3-e$. Assume both endpoint sums exceed $q$. Use the following three rows, indexed internally by $2,3,4$:
$$
 A=(h-1,c-1,f+a+b-q-1),\qquad
 B=(b-1,a-1,f+c+h-q-1),\qquad
 C_i=p-A_i-B_i .
$$
All row and column sums are $p$. The entries are nonnegative integers. Indeed $C_2,C_3,C_4$ are $q-1$ minus $b+h+e-q,a+c+e-q,f$, respectively, and the strict conditions bound all three subtrahends by $q-1$.

Use the [complete determinant](../../explore/circuit-general/tetrahedral-residue/README.md). In its zero-diagonal matrix $X$ set $x_{01}=x_{23}=x_{24}=x_{34}=1$ and leave $u_i=x_{0i},v_i=x_{1i}$ variable for $i=2,3,4$. Then $F=-\det X/2$ has constant one, with every term of equal degrees in $u$ and $v$. Write $(z)_{\downarrow k}=z(z-1)\cdots(z-k+1)$ for $k$ factors.

**Square identity.** The rational function
$$
 R(z)=\frac{\prod_i A_i! B_i!}{\prod_i(z)_{\downarrow C_i}}
                    [u^A v^B] F^z                                           \tag{1}
$$
is invariant under all row permutations, column permutations and transposition of any nonnegative integral square with line sum $p$.

Indeed, the coefficient in (1) is polynomial in $z$ by the finite binomial expansion in the selected degrees. For every integer $z\ge p$ complete the labels on five vertices by
$$
 m_{01}=2z-p,\quad m_{0i}=A_i,\quad m_{1i}=B_i,\quad
 m_{ij}=z-C_k\qquad(\{i,j,k\}=\{2,3,4\}).
$$
The upper bound $m_{01}\le z$ may fail here. We address that point below. The incident sums are $2z$, and the exponent on each of the four specialized variables is forced by the six others. The normalized determinant coefficient multiplied by the ten factorials is
$(-1)^z(2z-p)!(z!)^3 R(z)$.

Column permutations and interchange of the first two rows are immediate. The [inversion](2026-12-13-tetrahedral-residue.md#six-letters-from-inversion) fixing vertex 0 exchanges rows two and three. The [complement followed by inversion](../../explore/circuit-general/tetrahedral-residue/complement.md) at vertex 4, followed by swapping $0,2$ and $1,3$, exchanges the two diagonal entries of the upper left two by two block while fixing its two off-diagonal entries. The common line sum determines every other entry. This realizes transposition up to reversing the first two rows and columns.

### The one large label in this proof

For interpolation it is essential to justify these comparisons at all sufficiently large integers $z$, where $m_{01}>z$. We provide the continuation argument. Use $q=z+2$, $b_{ij}=1+m_{ij}$, and take $z>p+1$. Then the **only** power outside $(0,q)$ is $D=b_{01}>q$. The desired comparisons fix the position of this large power and its value. Work with the meromorphic function
$$
       J=K\frac{\prod_{i<j}\Gamma(b_{ij})}{\Gamma(q)^3},
$$
where $K$ is the position integral of the [complement proof](../../explore/circuit-general/tetrahedral-residue/complement.md) with vertex 4 omitted. The extra common divisor $\Gamma(q)^2$ is convenient for finite parts.

The transformations there preserve $J$ meromorphically in the powers with incident sums $2q$, also when $q$ varies. To clarify the dimension continuation, start on an open real convergence region near $b_{ij}=q/2$, with $q>2$. In the chart fixing the origin and a unit vector, resolve both variables into one longitudinal coordinate each, transverse radii $r,s$ and the transverse cosine $t$. The measure after the angle integrations is proportional to
$$
  (rs)^{2q-2}(1-t^2)^{q-2}\,dr\,ds\,dt
$$
times the two longitudinal measures. Normalizing by the Gaussian integral gives exactly the Schwinger prescription by elementary gamma integrals. In particular, for the inner point one may use the two longitudinal coordinates, along the unit vector and the transverse part of the outer point, and a radius of measure proportional to $\rho^{2q-3}d\rho$ in the remaining directions. This follows directly by replacing $(r,t)$ by $(rt,r\sqrt{1-t^2})$. Thus the inner three-neighbor Gaussian used for complementation holds at these real dimensions. Inversion about the origin preserves the transverse cosine and has the factor $(x^2)^{-2q}$ by the radial measure. This verifies the same changes of variables at nonintegral $q$. Meromorphic continuation follows by the [ordered Schwinger sectors](../../explore/five-d-cs-costello/order-six/k4/period.md), or locally by the following integral.

Fix vertices 2 and 3 at zero and a unit vector. Write $f_*=b_{23}$, $L=q-f_*$ and use the parameters $x,y,r,s$ for $02,03,12,13$ in gauge $x+y+r+s=1$. Put
$$
 A_0=x+y,\quad B_0=r+s,\quad M=(x+r)(y+s),\quad V=xyB_0+rsA_0 .
$$
The parameter of edge 01 is $t$. Gaussian integration and integration of the scale give the prefactor
$$
  \frac{\Gamma(L)\Gamma(f_*)\prod_{i=0}^3\Gamma(b_{i4})}{\Gamma(q)^3}
$$
times the integral of
$$
 t^D(t+A_0B_0)^{-f_*}(tM+V)^{-L}\,\frac{dt}{t}
$$
against the usual simplex density on $x,y,r,s$ with the four corresponding powers. In fact the two Gaussian polynomials are $t+A_0 B_0$ and $tM+V$, and the sum of the five integrated powers minus $2q$ is $L$.

For bounded $t$ the integrand is bounded in absolute value near our target by $t^{\Re(D-q)}M^{-\Re L}$ times the absolute simplex measure, up to the indicated logarithmic differential. This is integrable since $D>q$ and
$$
 b_{02}+b_{12}-L=q-b_{24}>0,\qquad
 b_{03}+b_{13}-L=q-b_{34}>0.
$$
For clarity, the bounded-$t$ expression is the same continuation from convergence. After removing $t>2$, the remaining integral converges on a convex domain in the real parts by Hölder's inequality, containing both the original open region and our target. For $t>2$, expand the two last factors in $1/t$ after extracting $t^{-q}M^{-L}$. This converges uniformly since $A_0B_0,V/M\le1$. The only pole at the target is at most simple, from the term of degree $D-q$ in $1/t$. The integral of that coefficient with its prefactor is analytic there. Indeed each term is a multiple of
$$
      M^{-L}(A_0B_0)^i(V/M)^j,\qquad i+j=D-q
$$
where the right side of the index constraint is fixed at its target integer. Each monomial of $V^j$ has total degree at least $j$ in each of the pairs $(x,r),(y,s)$. Splitting the simplex by $x+r$ and the two fractions inside the pairs gives three beta integrals with **positive** arguments.

Along two paths with $q$ increasing by $\epsilon$ and $D$ fixed, the finite parts of $J$ consequently differ by a rational number at integral labels. Only the difference of directional derivatives of that pole coefficient can enter. This is a derivative at fixed $q,D$. At the positive integer arguments each beta derivative is rational because the Euler constants cancel in its gamma ratio. They also cancel in the displayed prefactor since $L+f_*=q$ and $\sum b_{i4}=2q$. The finite Taylor weights are polynomials over the rationals, and all path slopes used here are rational.

Now use the particular path keeping the five integrated powers fixed and increasing $f_*$ by $3\epsilon$. The [dimension shift and triangle proof](../../explore/circuit-general/tetrahedral-residue/README.md#dropping-to-dimension-four) applies meromorphically with the same $z$ and final dimension $4+2\epsilon$. After removing the common bubble factor of that proof, the integral has at most the one simple pole just established. Through the finite part every term is rational except the unit kite. The dimension shift multiplier is rational in $\epsilon$. In $J$ the remaining factor is the common bubble factor times $\prod\Gamma(b_{ij})/\Gamma(q)^3$. Its constant and linear terms are rational. Indeed the bubble factor has logarithmic derivative $2\gamma_{\rm E}$ with $\gamma_{\rm E}$ Euler's constant, while the gamma quotient contributes $-(5-3)\gamma_{\rm E}$ plus a rational number. Thus the finite part of $J$ is rational plus $\zeta(3)$ times
$$
 \frac{6}{\Gamma(q)^3(2z+1)!}
        \Big(\prod_{i<j}m_{ij}!\Big)[x^m] (\det X/2)^z .
$$
This reasoning uses no regularity assumption on the full dimension-shifted combination beyond the simple pole bound.

The transformed path has the same $q,D$ variation. Replacing it by the particular path for the transformed labels changes only the rational part. The irrationality of $\zeta(3)$ now gives the necessary coefficient equalities. This proves the symmetries for all sufficiently large integer $z$ and hence proves (1) as a rational function identity.

### Specialization to odd dimension

To recover the half-integral result, specialize $z=\nu=q-2$. There are no zeros in the falling factorial denominators. Identify the four side variables of the [square-root formula](../../explore/circuit-general/tetrahedral-residue/odd.md) with $x_{13},x_{12},x_{03},x_{02}$ in order, its Laurent variable with $x_{01}$, and set $x_{23}$ and the edges to vertex 4 to one. With $n=q-3/2$ the expansion is $(-1)^n(-P)^\nu$. The term of $x_{01}$-degree $e-1=2\nu-p$ has degree $p$ separately in the two rows of side variables including the two edges to vertex 4. This follows by homogeneity at vertices 0 and 1 in the determinant expansion around the leading monomial $-x_{01}^2x_{23}x_{24}x_{34}$. Thus restoring the two omitted exponents gives exactly $[u^A v^B]F^\nu$. Equivalently, define $b_{ij}$ using the completion above at $z=\nu$. Then
$$
 [\pi^3] I_q\prod_{i=0}^3\Gamma(b_{i4})
 =
 \frac{(-1)^n\Gamma(e)\Gamma(\nu+1)^3}
      {\Gamma(q)(2n)!}\,R(\nu).                                  \tag{2}
$$
The gamma factors remain finite and nonzero even when a half-integral omitted power is negative. Hence a single square suffices for every admissible representative of its permutation and transpose class.

## An infinite family with vanishing cubic coefficient

For any positive integer $k$ put
$$
 L=k(k+1)/2,\qquad d=L+2L(L+k+1),\qquad q=d+L+k+5/2.
$$
Then the powers
$$
           (q-3,d+k+2,2,d+1,2,2L+k+1)                           \tag{3}
$$
sum to $3q$. Each lies strictly between zero and $q$. The incident sums at the half-edge endpoints are $q+d+k+1$ and $q+d$, both strictly between $q$ and $2q$. The other two are $2q-1$ and $2L+k+5<2q$, giving strict convergence. In the square permute the rows to $(C,A,B)$ and columns to $(3,4,2)$. Writing $b_*=d+k$ and $p=d+b_*+1$, the rows become
$$
              (0,2,p-2),\qquad(d,b_*,1),\qquad(b_*+1,d-1,1).
$$
For these first two rows set $u=(0,x,1)$ and $v=(r,s,t)$. By direct determinant expansion,
$$
 F=(1-r)(1-xr-(1-x)s)+t(1-x)(1-xr).
$$
The coefficient of $s^{b_*}t$ in $F^\nu$ is
$$
 \nu(-1)^{b_*}\binom{\nu-1}{b_*}
                (1-x)^{b_*+1}(1-xr)^{\nu-b_*}(1-r)^{\nu-1}.
$$
Extracting $x^2 r^d$ from the last product and dividing by
$(-1)^d\binom{\nu-1}{d}$ gives
$$
 \binom{b_*+1}2-\frac{d(b_*+1)(\nu-b_*)}{\nu-d}
       +\frac{d(d-1)(\nu-b_*)(\nu-b_*-1)}{2(\nu-d)(\nu-d+1)}
 =\frac{\nu(d^2+kd+L-(d-L)\nu)}{(\nu-d)(\nu-d+1)} .
$$
The numerator vanishes since $\nu=d+L+k+1/2$ and $d-L=2L(L+k+1)$. By (2) and positivity, (3) gives a strictly positive rational multiple of $\pi$. The first two members at $q=23/2,93/2$ also pass the independent residue calculation below.

## An independent positive-star calculation

Write $q=m+1/2$ with $m\ge2$ integral and $H=m-1$. Among the two vertices outside the half-edge, at least one has incident sum above $q$ because their sums add to $3q+e-f>2q$. Use such a vertex as the center of the [position star](../../explore/circuit-general/three-point-periods/README.md#the-independent-three-point-integrations). Write $t_i$ for its three incident Schwinger powers and $s_i$ for the opposite ones, with $s_3=f$. Put
$$
 b_*=\sum t_i-q>0,\quad v_i=m-\sum t_j+t_i,\qquad
 d_i=\max(v_i,-1-v_i).
$$
Thus the three Bessel orders are $v_i+1/2$. For integers $0\le k_i\le d_i$ put
$$
 K=\sum k_i,\quad
 E_i=2s_i-2m-v_i-1-k_i,\quad
 W=(H-1-K)!\prod_i\frac{(d_i+k_i)!}{2^{k_i}k_i!(d_i-k_i)!}.
$$
The positive Bessel expansion gives $K<H$ termwise by convergence. The factors of $W$ are integral since the quotients are $\binom{d_i+k_i}{2k_i}(2k_i-1)!!$, with the empty product one. Let $g(x)$ mean $\Gamma(x)$ with the factor $\sqrt\pi$ removed at half integers.

For each cyclic choice $(a,b,c)$ of $(E_1,E_2,E_3)$ put $r=-1-a,s=-1-b$. If either is negative take $B_H(a,b,c)=0$. Otherwise use the integer
$$
 B_H(a,b,c)=[x^r y^s] (1-2x)^H(1-2y)^H
                      (2x+2y-1)^H(1-x-y)^c .
$$
Then
$$
 [\pi^3]I_q=
 \frac{2^{4-3m}\prod_i g(q-s_i)}
      {3g(q)g(m)g(b_*)}
 \sum_{k_1,k_2,k_3} W \sum_{\rm cyclic} B_H(a,b,c).             \tag{4}
$$

For the derivation use normalized side lengths $u,v,w$ with $u+v+w=2$ as in the [triangle integration](../../explore/circuit-general/three-point-periods/README.md). The coefficient of $\pi^2$ on a Laurent monomial in the triangle finite part is one sixth the sum of its three double residues, each taken in two independent side lengths at zero with the third equal to two minus their sum. To see this, eliminate any nonnegative power by the relation on the side lengths. On a two-variable monomial $u^i v^j$ the finite-part beta formula gives contribution $1/6$ exactly at $i=j=-1$, and zero otherwise. Indeed the two gamma numerator poles both have to occur and the denominator $\Gamma(i+j+3)$ must be regular. Only the residue in $u,v$ can contribute in this case. If all three exponents are negative, multiply by $(u+v+w)/2$ repeatedly until the preceding case applies. The same identity holds at each residue. Finite-part evaluation is linear, so the rule also holds after inserting $\prod(1-u)^H$ over the three sides.

For clarity, the positive star at $(k_i)$ supplies the side exponents $-v_i-1-k_i$ and perimeter power $K-H$. The direct factors and side measure add $1-2(q-s_i)$ to each exponent, giving $E_i$. The power of two from the star is $2^{1-H}$ after extracting $W$, and the measure contributes $2^{K-H+2+2H}$. The star and direct gamma factors give $\prod_i g(q-s_i)/(g(q)g(m)g(b_*))$ and the common remaining factor of $\pi$. In each residue rescale $u=2x,v=2y$, giving $2^{a+b+c+2}=2^{-3m-K+2}$. Multiplying these constants and the residue factor $1/6$ gives (4). The script extracts the bivariate coefficient by using $x+y$ in the last two factors and an ordinary binomial expansion. This calculation of the cubic coefficient uses neither a momentum recursion nor a dimension shift.

## Exact counts

The [replay](2026-12-13-odd-tetrahedron.py) enumerates **587,352** strict orbits through $q=37/2$ using the stabilizer of edge 01. Formula (4) is checked at both available stars in 513,228 cases. There are 243,495 negative, 92,380 zero and 251,477 positive cubic coefficients. Of the zeros 92,313 are forced by an endpoint. The remaining 67 split as follows.

| $q$ | Line sum | Representative rows of the square | Counts before transposition |
|---:|---:|---|---|
| $17/2$ | 8 | $(0,2,6),(3,4,1),(5,2,1)$ | 9 and 9 |
| $23/2$ | 16 | $(0,2,14),(7,8,1),(9,6,1)$ | 2 and 2 |
| $29/2$ | 16 | $(0,4,12),(7,7,2),(9,5,2)$ | 9 and 9 |
| $37/2$ | 17 | $(0,2,15),(7,9,1),(10,6,1)$ | 9 and 9 |
| $37/2$ | 28 | $(0,13,15),(13,9,6),(15,6,7)$ | 9 |

For every high-endpoint case the left side of (2) divided by $\pi$ agrees throughout its square class. The script compares all 56,189 coefficients through $25/2$ by ordered rational digests with the [square-root and momentum table](../../explore/circuit-general/tetrahedral-residue/odd.json). Beyond that range every exceptional zero is checked directly against the square-root expansion. A further [full triangle evaluation](../../explore/circuit-general/cores/odd_three_point.py) gives each positive coefficient of $\pi$ in the [receipt](2026-12-13-odd-tetrahedron.json).

~~~sh
python3 -B 2026-12-13-odd-tetrahedron.py | cmp - 2026-12-13-odd-tetrahedron.json
~~~
