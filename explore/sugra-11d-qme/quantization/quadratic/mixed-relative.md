# A global relative lift of the fifth insertion

Use the [first two quotient inputs](cone.md#the-complex-of-equations) $A+\epsilon B$ before restricting the first jet, with support in $f=F_0=0$. The absolute pair $\Delta_5(A+\epsilon B)$ in degrees $13,15$ at weights $35,45$ is cohomologous **with this support** to a pair in the linear-basic complex. The pair differential is $Q+\epsilon V_J$, with $\epsilon^2=0$.

## Seven inputs at principal weight forty-five

Write $S$ for the [integrated positive complex](../../curvature-coupling/fourth-order/STRONG.md), including the ten constant-form conditions. We need
$$
 \dim S^7_{55}=96,\qquad
 H^{12}(E(5|10),\mathfrak{sl}_5)_{45}=0 .
$$
For the dimension use the [fixed positive length calculation](../../curvature-coupling/fourth-order/endpoint.md#fixed-positive-length) at length seven with $T=9$. The ordinary degree on the diagonal is twelve. For $b\ge0$ the Laurent support row has total pole $10+b$. With $5-j$ translations the positive cost is $45-b-2j$ and the degree is $12-b-j$. Thus the Euler sum with positive sign on the diagonal uses the sign $(-1)^{b+j}$.

Here is a direct evaluation using the [positive characters](../../curvature-coupling/third-order/uniqueness/weight25/#laurent-euler-calculation). Let $z_1,\ldots,z_5$ be the eigenvalues of the lower-index character $V$, of product one. Use a variable $t$ for cost. Form the degree-seven coefficient in positive letter count, using symmetric powers for odd costs and exterior powers for even costs. Multiply by
$$
 \frac{\prod_{1\le i\le5}(1-t^2 z_i)}
      {\prod_{1\le i<j\le5}(1+t/(z_i z_j))}.
$$
The numerator accounts for the missing translations and the denominator for the Laurent powers. Take the coefficient of $t^{45}$ and average with the Weyl density $\prod_{i\ne j}(1-z_i/z_j)$, with the Weyl factorial removed on unordered tuples.

For a word with $x$ vectors and $w$ forms, the total exponent per determinant is $(9+w-b)/2$. After subtracting this from each axis the exponents sum to zero, and each is at least
$$
       -4-x-b-(9+w-b)/2\ \ge\ -31
$$
by $2x+w+b\le45$. Thus averaging over the product-one grid of 37th roots is exact. A surviving monomial must have all exponents congruent modulo 37, hence all divisible by 37 and then all zero by the bound. Repeated roots have zero density.

The [replay](mixed-relative.py) uses $64$ as a 37th root modulo $(64^{37}-1)/63$. Every nontrivial power less than 37 differs from one by a unit, checked together with the Newton and averaging divisors. Consequently the same character average works over this ring. Its modulus exceeds twice the absolute bound
$$
             32\binom{48}{10}\left(45\cdot5\binom{28}{4}\right)^7 .
$$
Indeed the translation exterior algebra has dimension 32, $b\le38$ and there are ten Laurent variables. At each of the 45 costs the dimension of one letter is at most $5\binom{28}{4}$ by the positive character formula. This bounds the Euler sum by the total dimension before taking invariants. The result on $11781$ unordered distinct tuples after division by $37^4$ is $\chi_7=227$.

At shifted puncture degree $-1-b$ use the [orbit calculation](../../curvature-coupling/fourth-order/endpoint.md#computing-the-missing-dimensions). With $n$ planar, $u$ shear and $c$ traceless normal letters, planar weight $r$, $2-j$ planar translations and shear degree $6-a$, its equations are
$$
 n+u+c=7,\qquad r=9+b+c-2j,\qquad a=u+3c-27-3j+3b.
$$
For $b\ge-2$ the bound $r\ge3$ excludes both lower transport exceptions. Thus $j=0$, and $0\le a\le6$ implies $b\le11$. The [trace calculation](../../curvature-coupling/third-order/uniqueness/weight25/#stabilizer-cohomology-by-trace-removal) gives zero dimensions through $b=6$ and
$$
 \begin{array}{c|rrrrr}
 b&7&8&9&10&11\\ \hline
 \text{dimension}&1&20&308&553&133
 \end{array}
$$
above. In particular neither the diagonal nor its two neighboring degrees contribute. All later maps internal to the displayed negative degrees cancel in the alternating sum. The exact sequence of supports therefore gives
$$
                \dim S^7_{55}=227+1-20+308-553+133=96 .
$$
The [seven-input differential](mixed-96.md) has rank at least 96. Hence the kernel is zero. The [relative comparison](../../curvature-coupling/fourth-order/STRONG.md#the-two-filtrations) identifies its cohomology with the indicated degree-twelve group.

Run `python3 -IB mixed-relative.py | cmp - mixed-relative.log` with Python FLINT for the [character check](mixed-relative.log).

## Lifting the two coefficients together

In ordinary cochains let $\mathcal R,\mathcal A,\mathcal U$ be the linear-basic complex, the invariant absolute complex and their quotient. The [low-degree calculation](regular/bianchi.md#transfer-and-the-fifth-input) at $T=7$ gives relative vanishing through degree ten. At $T=9$ the [six-input ranks](cone.md#removing-the-first-two-columns-together) give relative vanishing through degree eleven, now extended through twelve. The linear-field filtration of the quotient starts with positive scalar $\mathfrak{sl}_5$ cohomology, whose least degree is three. It follows that
$$
                 H^{13}(\mathcal U)_{35}=H^{15}(\mathcal U)_{45}=0 .
$$

At weight 35 the [absolute puncture](regular/physical.md#lifting-to-support) has degrees $2,9,11,18$ and the [relative puncture](../odd/support.md#the-relative-puncture) has only even degrees. Thus forgetting $f$ support at degree thirteen is an isomorphism on the absolute group and a surjection on the relative group. By the preceding quotient vanishing, the first absolute coefficient has a relative representative with support. At weight 45 both punctures are acyclic, hence the degree-fifteen quotient vanishing holds also with support.

Explicitly subtract a supported absolute pair boundary to put the first coefficient in $\mathcal R$. If its primitive is $H$, the second coefficient changes by $-V_J H$. Its $Q$ image is now relative since $V_J$ preserves basic cochains. Its projection to the supported quotient is closed and therefore exact at degree fifteen. Lift a quotient primitive to the supported absolute complex and subtract its pair boundary starting at $\epsilon$. Both coefficients are now relative and satisfy the joint equation. No independently chosen second primitive or relative vanishing at degree sixteen is needed.
