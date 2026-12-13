# Sharp span for fixed coordinate lists

Use the [unsplit arms](arms.md), with $s\ge1$ squares.
Call the depths $2u+1$ and $2v$ in order of odd then even depth,
reversing the traversal if necessary. Write $H=s+u+v$ for the index
called $h$ there. Set
$$
 K=s+|u-v-2|.
$$
For a single generic balanced **rational** assignment, fix **any**
ordered list of the two coordinate indices, of any length at least $K$.
Vary only the directed edges, allowing repetitions. The rational span
of the resulting integrated products of original currents against the
signed geometric density is exactly
$$
 \boxed{\displaystyle
 \pi^{H+1}\operatorname{span}_{\mathbb Q}
 \{1,\pi^2,\ldots,\pi^{2s}\}.}
$$
The assignment can be the same for every list and every length on
that graph. Here generic means outside a proper algebraic set specified
below. The bound $K$ is sufficient. We do not claim it is minimal.
For [split markings](#split-marked-pairs) the same conclusion
holds with one extra slot when $H$ is odd.
These are individual geometric integrals, before any colour or assignment sums.

The proof first determines which completed squares contribute a
$\pi^3$ term. This will give products of all degrees from zero through
$s$. We then recover them by varying edges at fixed coordinate indices.

## One signed tetrahedron

Use the [tetrahedron integral](../../k4/period.md).
For integers $h\ge1$ and $1\le i\le 2h$, set
$$
 Q=2h+7/2,\qquad g=Q-i,\qquad f=3+i .
$$
Use opposite edge indices $g,f$, unit indices on the other four
edges $l_1,l_2,l_3,l_4$ in [square order](README.md), and numerator
$(l_1l_4-l_2l_3)^{2h}$. Call the integral $T(h,i)$.
It is strictly positive and belongs to
$\pi\mathbb Q+\pi^3\mathbb Q$ by termwise convergence and the
one-half-integer evaluation. We prove
$$
 [\pi^3]\,T(h,i)\ne0\qquad\Longleftrightarrow\qquad i\le h+1.
$$
The notation extracts the rational coefficient in this two-term expression.

### Reduction to a single series

Fix $\sum l_j=1$, let $F=l_2+l_4$, $G=l_3+l_4$ and
$L=l_4-FG$. The coordinate Jacobian has absolute value one.
Eliminating the square cycle from the metric gives, for opposite
lengths $a,b$,
$$
 U=(a+F(1-F))(b+G(1-G))-L^2 .
$$
Expand $U^{-Q}$ in $L^2$ and integrate $a,b$ by beta integrals.
The $n$th term contributes
$$
 \frac{\Gamma(g)\Gamma(f)}{\Gamma(Q)}
 \frac{\Gamma(n+i)\Gamma(n+Q-f)}{n!\Gamma(n+Q)}
 \frac{L^{2h+2n}}{(F(1-F))^{i+n}(G(1-G))^{Q-f+n}} .
$$
All terms are nonnegative. By exchanging a row or both rows and
columns we can take $L>0$, $F<G$ and multiply by four.
Then $0<L<F(1-G)$. Integrate $L$, put
$G/(1-G)=y$, $F/(1-F)=ty$ and write $r=i-h$, $c=3-2r$.
This gives
$$
 \frac{T(h,i)}{M}=\sum_{n\ge0}R(n)
       \int_0^1 t^{h+1-r+n}I_c(t)\,dt,\qquad
 M=\frac{4\Gamma(g)\Gamma(f)}{\Gamma(Q)},
$$
$$
 R(n)=\frac{\prod_{j=1}^{h+r-1}(n+j)}
 {(2n+2h+1)\prod_{j=h-r}^{2h+2}(n+j+1/2)},\qquad
 I_c(t)=\int_0^\infty\frac{y^{3/2}\,dy}{(1+ty)^c(1+y)^{5-c}}.
$$
In particular $M$ is rational, and the denominator degree of $R$
exceeds the numerator degree by five.

### The two polynomial cases

For $r\ge2$, set $N=2r-3$. The first factor in the integrand is a
polynomial, giving
$$
 I_c(t)=\sum_{j=0}^N b_j t^j,\qquad
 b_j=\binom Nj\mathrm B(5/2+j,5/2+N-j)
$$
with Euler beta function $\mathrm B$. The coefficients lie in
$\pi\mathbb Q$ and $b_j=b_{N-j}$. The $t$ integral adds denominators
$n+h+2-r+j$, all cancelled by the numerator of $R(n)$.
The only possible double pole is $n=-h-1/2$, where
$\sum_j b_j/(3/2-r+j)=0$ by pairing $j$ with $N-j$.
Only simple half-integer poles remain. Their sum over $n\ge0$
is rational after removing $\pi$, since the residues sum to zero
and all the offsets differ by integers.

For $r\le-1$ take $N=-2r-2$ instead. Expanding the second factor
gives $I_c(t)=\sum_{j=0}^N b_j t^{-5/2-j}$ with the same formula
for $b_j$. The additional denominators are $n+h-r-1/2-j$.
Their offsets lie strictly below those of the product in the
denominator of $R(n)$. Exactly $j=-r-1$ gives a double pole at
$n=-h-1/2$. As $\sum_{n\ge0}(n+1/2)^{-2}=\pi^2/2$, we obtain
$$
 [\pi^3]\,\frac{T(h,i)}{M}=
 \frac{b_{-r-1}}{2\pi}
 \lim_{n\to-h-1/2}(n+h+1/2)R(n)\ne0 .
$$

### The two central cases

For $r=0,1$ put $t=z^2$ and $w=2n+2h+1$. Then
$$
 \frac{T(h,i)}{\pi M}=\int_0^1 J(z)\sum_{n\ge0} R(n)z^w\,dz,\qquad
 J(z)=\frac{2z^{c-1}I_c(z^2)}{\pi}
 =\begin{cases}
 3z/(4(1+z)^4)&r=0,\\
 (z^2+4z+1)/(8(1+z)^4)&r=1.
 \end{cases}
$$
For an elementary derivation substitute $x=y/(1+y)$ in $I_c$.
The numerator becomes $[x(1-x)]^{3/2}$ and the denominator
$(1+(z^2-1)x)^c$. For $c=1$ divide $x^2(1-x)^2$ by this linear
denominator and integrate against $dx/\sqrt{x(1-x)}$.
The reciprocal denominator has integral $\pi/z$ under this measure.
For $c=3$ replace the constant one in the linear denominator by
$a$, differentiate twice in $a$ at fixed linear coefficient and
divide by two.

Write the partial fractions
$$
 R(n)=\frac{D}{w^2}+\sum_{j=-r}^{h+2}\frac{C_j}{w+2j}.
$$
Here $D\ne0$. Expanding at infinity gives
$\sum jC_j=D/2$ and $\sum j^3C_j=0$.
Let $A(z)=\sum_{b\ge0}z^{2b+1}/(2b+1)^2$,
$B(z)=\operatorname{arctanh}z$ and $S(z)=\sum C_jz^{-2j}$.
Termwise summation gives
$$
 \sum_{n\ge0}R(n)z^w=D A(z)+S(z)B(z)+E(z)
$$
where $E$ removes the powers below $2h+1$ and is an odd Laurent
polynomial. Its only possible positive power is $z$. Indeed the
coefficient of $z^{2b+1}$ in $D A+S B$ for $1\le b<h$ equals
$R(b-h)=0$. For $r=1$ we also have $R(-h)=0$, but $B$ has no
negative powers, so the omitted $j=-1$ summand gives
$[z]E=-C_{-1}$.

Define $F_0(z)=D\int_0^z J(t)\,dt$ and $a=F_0(1)$.
This is a rational primitive with $F_0(\infty)=2a$ by inversion.
Direct integration gives $a=D/16$ for $r=0$ and $a=D/12$ for $r=1$.
The residue of $J S$ at zero is $-2a$ in both cases. Indeed the
residues of $J z^{-2j}$ there are respectively $j^3-j/4$ and
$(j^3-j)/3$, so the two moment sums above suffice.
At infinity $J S$ has no $1/z$ term, as follows by expanding $J$.
Consequently
$$
 P'(z)=J(z)S(z)-F_0(z)/z+2a/z,\qquad P(1)=0
$$
defines a rational $P$. The residues at zero and infinity vanish
and $-1$ is the only other possible pole.

Since $A'=B/z$ and $B'=1/(1-z^2)$, the integrand is exactly
$$
 (F_0 A+P B)'-2a B/z+J E-\frac{P}{1-z^2}.
$$
The last two terms together have a rational primitive. Their only
possible finite poles are zero and $-1$. The residue at zero
vanishes from the identity itself, since the original integrand is
regular and the differentiated expression meromorphic there.
At infinity for $r=0$, $J E$ decays at least quadratically and
$P$ is bounded. For $r=1$ the leading terms of $J E$ and
$P/(1-z^2)$ are both $-C_{-1}/(8z)$, so the residue at infinity
also vanishes. This proves the primitive claim including the
possible pole at $-1$.

Integrate first from a positive cutoff to one. The lower endpoint
expansions of all primitives have rational constant terms. The
negative powers cancel since the original integral converges.
At one $P B$ tends to zero and $A(1)=\int_0^1 B(z)\,dz/z=\pi^2/8$.
It follows that
$$
 [\pi^3]\,\frac{T(h,i)}M=\frac a8-\frac{2a}8=-\frac a8\ne0 .
$$
This finishes the criterion.

## Opposite terminal powers

Remove $(\delta\epsilon)^{H+1}$ from the [signed density](arms.md).
Use the incoming edge of the terminal three-edge path on each arm.
By the corner inverse there, its response to one antisymmetric unit
at the **opposite** end is
$$
 (-1)^s\,t_*^{\rm opposite}
 \frac{(\prod_{\rm both\ arms} a_j)\prod_{i=1}^s L_i}{U}.
$$
An antisymmetric unit means scalar injections $1,-1$ in the
given order. Raise the response at the odd-depth receiver to
power $A$ and that at the even-depth receiver to power $B$.
For $e=H+A+B$ odd, the integral vanishes by reflection of one
end. For $e=2h$ use $Q=e+7/2$.
The power of every direct length and of every $L_i$ is $e$.
The odd-depth and even-depth middle lengths have powers
$e-A$ and $e-B$ respectively.

For clarity, the whole integral with common brackets removed is
$$
 (-1)^{H(s+1)+s(A+B)}
 \frac{(2H+1)!!}{2^{H+1}}
 C(2u+1,A)\,C(2v,B)
 \prod_{i=u+A+1}^{u+A+s} T(h,i)
 \prod_{i=u+A+1}^{u+A+s-1}
 \frac{\Gamma(Q)}{\Gamma(3+i)\Gamma(Q-i-1)} .
$$
Here $C(d,a)$ starts at
$1/((e+1-a)(e+2-a))$ with merged index $b=e+3-a$.
For each of the $d$ layers multiply by
$\mathrm B(5/2,Q-b)/((b-5/2)(b-3/2))$
and then replace $b$ by $b-1/2$. This is the parallel beta
integral followed by the two unit leads. All arguments are
positive since $e-a\ge H$ and $H=s+u+v$.
The final odd-depth index is $Q-u-A-1$ and the even-depth
index is $3+u+A+s$. These give the indicated tetrahedra and
[two-link factors](transfer.md). Reversing traversal transposes
the square matrix and does not change its determinant.
All indices $i$ satisfy $1\le i\le e$.

The two folds contribute $u+v+1$ factors of $\pi$ with a
nonzero rational multiplier. Divide the whole integral by
$\pi^{H+1}$. Its degree in $\pi^2$ is precisely
$$
 \#\{u+A+1\le i\le u+A+s:\ i\le h+1\}
 =
 \max\left(0,\min\left(s,\frac{s-u+v+B-A}{2}+1\right)\right).
$$
Here $\#$ counts integers satisfying the conditions. The one-square
criterion and positivity ensure the leading coefficient cannot vanish.

Use just $(A,B)=(j,0),(0,j)$ for $0\le j\le K$ with $H+j$ even.
As $B-A$ ranges from $-K$ to $K$ in steps of two, the degree
runs from zero to $s$ in unit steps, possibly repeating an endpoint.
Indeed $H$ and $K$ have the same parity, and
$K=\max(s-u+v+2,s+u-v-2)$.
Choosing one product per degree proves full rank since $\pi$ is
transcendental.

## One assignment for all coordinate lists

The preceding responses need to be recovered from actual current
products. In the source conventions of the [arm formula](arms.md),
choose
$$
 p_0=(1+t/2,1),\quad p_1=(-1+t/2,-1),\quad
 p_2=(1-t/2,1),\quad p_3=(-1-t/2,-1).
$$
The bracket product is $-t^2$. After removing its $(H+1)$st power,
every integrated word of length $k$ is polynomial in $t$ of degree
at most $k$, coefficientwise in $\pi^2$ after also dividing by
$\pi^{H+1}$. This follows from the finite tree expansion.
We first compute the constant coefficients, where $P=0$ and the
two coordinates each have antisymmetric unit injections at both ends.

For either selected terminal edge write $C$ for the opposite response,
and $x$ for the middle length on its own end. The scalar current in
either coordinate at $t=0$ is
$$
 C-x\,\partial_x\log U .
$$
Indeed the unit forcing on its own terminal cycle is $-x$ and the
diagonal inverse metric entry is $\partial_x\log U$ since only that
cycle traverses the middle edge. The numerator of $C$ is independent
of $x$. Write $I_j$ for the integral of $C^j$ against the density
with common brackets removed. The integral of the actual terminal
power $k$ at $t=0$ after this removal is
$$
 \sum_{j=0}^k
 \binom kj(-1)^{k-j}
 \left(\prod_{r=0}^{k-j-1}
 \frac{H+1+r}{H+7/2+j+r}\right)I_j .
$$
To obtain the multiplier, fix scale outside this edge and use the
positive affine form of $U$ in $x$. The $x$ weight in $I_j$ is
$x^H U^{-H-7/2-j}dx$. Inserting $(x\,\partial_x\log U)^{k-j}$
gives the displayed beta ratio. Thus the change between the two
lists of moments is triangular with diagonal one. Using both ends
and all $k\le K$ recovers every degree proved above.

Now fix any coordinate list of length $K$. Use the first $k$ slots on
one terminal edge and fill each remaining slot by the signed incident
sum at $X_0$. By conservation each such sum is the corresponding
coordinate of $p_0$, equal to one at $t=0$. These are finite signed
sums of words on the prescribed list. Their coefficient matrix at zero
therefore has rank $s+1$. Select a nonzero maximal minor. Its polynomial
in $t$ has degree at most $(s+1)K$. There are at most $2^K$ lists.
Thus some positive integer
$$
 1\le t\le 1+2^K(s+1)K
$$
keeps the chosen minor of every list nonzero, with nonzero bracket
product and both coordinates of $p_0$ nonzero. Restore the brackets
at that **single** assignment. Any longer list is handled by the
same conservation sums on its remaining slots and division by the
resulting nonzero rational factor. This also specifies the exceptional
algebraic set for general assignments by the vanishing of a chosen
minor, either bracket, or either coordinate of $p_0$.
The matching upper bound for every word is proved in [arms.md](arms.md).

## Split marked pairs

The same conclusion holds for the [split placements](split.md), with
a sufficient length $K+1$ if $H$ is odd and at least one end is split.
Use $K$ in all other cases. The argument uses powers of a single
receiver at a time. This avoids requiring separate directions for
the two antisymmetric inputs. At a split receiver use the incoming
edge of its final parallel layer.

Keep $I_j$ for the **unsplit** opposite response integral on the
chosen receiver. In the expansion of the actual $k$th power at
zero after removing the brackets, choose $j$ opposite factors
and $b=k-j$ same-end factors. Only $H+j$ even contributes by
reflection at the sending end. On an unsplit sending end reverse
the path, its leads and the end square rows, exchanging the
injections. On a split sending end simply interchange the two
marked paths. In each case the same-end response is unchanged and
the opposite response changes sign. A split sending end adds the
factor $-2/3$ to every surviving term by the sender beta ratio in
[the split calculation](split.md#recovering-every-opposite-power-witness).

For an unsplit receiver retain the preceding signed beta ratio.
For a split receiver odd $k$ gives zero. For even $k$ replace
the multiplier of $\binom kj I_j$, before the sender factor, by
$$
 (-1)^{H+1}\frac{\pi}{4\,\mathrm B(5/2,j+1/2)}
 \frac{(H+1)(H+2)}{(H+b+1)(H+b+2)}
 \prod_{a=0}^{b-1}\frac{H+1/2+a}{H+j+7/2+a}.
$$
To verify this, let $X,Y$ be its two path totals, $S=X+Y$ and
$r=XY/S$. Write $L=XY(v'-u')$ using the two downstream fractions
$u',v'$. At this layer the weight contains $L^{H+b} S^{j-b}$
and $(\partial_r\log G)^b$, where $G$ is the polynomial after
parallel reduction. The signed density contributes the additional
$(-1)^{H+1}$. The fraction integral of $(v'-u')^{H+b}$ vanishes
for odd $H+b$, equivalently odd $k$. For even $k$ it equals
$2/((H+b+1)(H+b+2))$. The branch share integral gives $\pi/8$,
and the remaining local weight is
$$
 r^{H+b-1/2}G^{-H-j-7/2}(\partial_r\log G)^b\,dr .
$$
Relative to the $b=0$ radial integral this yields the displayed
product by the beta substitution for $G$ affine in $r$.
The unsplit coefficient at identical radial power for $b=0$
is $\mathrm B(5/2,j+1/2)/((H+1)(H+2))$.
This gives the stated multiplier and all factors are rational.

To recover $I_j$ for $0\le j\le K$ with $H+j$ even, take $k=j$
at an unsplit receiver and $k=j+(H\bmod2)$ at a split receiver.
The largest contributing exponent in each row is $j$ and its
multiplier is nonzero. This again gives a triangular calculation.
The same assignment argument applies with the new sufficient length
in place of $K$, including for two split ends and odd $H$.

## Exact checks

The [replay](sharp.py) compares the closed $\pi^3$ coefficient with
the signed sum of [momentum integrals](../../k4/period.py) in
64 distinct square settings. It verifies all predicted degrees
and the ranks of the terminal moment matrices after the beta
transformation for 180 ordered depth and marking choices covering $1\le s\le5$,
$m+l=1,3,5$. Four actual quadratic terminal moments at zero after
bracket removal are independently checked by the full
[tree transfer](chain.py) at $s=2,3$.
The [receipt](sharp.json) gives example terminal powers with side $0$ left
and $1$ right, in increasing opposite-response degree order.

~~~sh
python3 -B sharp.py | diff -u sharp.json -
~~~
