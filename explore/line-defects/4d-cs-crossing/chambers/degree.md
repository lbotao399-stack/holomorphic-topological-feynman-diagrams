# Exact dependence of the Wilson connection on rank and power

The linear coupling on the quantum line has [ordered two-input coefficients](links.md)
$e_j$ multiplying $\hbar^j\rho(\partial_z^j X)$, with $e_0=1$ and all odd coefficients zero. Keep the [trace pairing and zero first derivative](../powers/README.md). The results below concern the connection itself, including the coefficients with no individual closed integral evaluation yet known.

## The polynomial and the determining ranks

For a symmetric power of degree $m$ at rank $N$, put $n=N$. For an exterior power put $n=-N$. Define
$$
 A=m^2+(m-1)n .
$$
For every $k\ge1$ the **same** polynomials $P_{k,r},Q_{k,r}$ give the coefficient on both types of line:
$$
 \boxed{\displaystyle
 e_{2k}=
 \frac{A^k}{2^{2k}(2k+1)!}
 +\sum_{r=1}^k n^{2r}P_{k,r}(A)
 +(A-1)\sum_{r=0}^{k-2}n^{2r+1}Q_{k,r}(A),}
$$
where $\deg P_{k,r}\le k-r$ and $\deg Q_{k,r}\le k-r-2$. The second sum is empty at $k=1$. As usual, on a determinant line the formula continues the scalar while the Lie algebra action itself is zero. The determining physical samples at order $2k$ are
$$
 \begin{array}{c|cc}
 N & \operatorname{Sym}^m & \bigwedge^m \\
 \hline
 2r\ (1\le r\le k) & 1\le m\le r & 2\le m\le r .
 \end{array}
$$
Their count is $\sum_{r=1}^k(2r-1)=k^2$. This is the dimension of the remaining polynomial space. Each sample is an explicitly bounded series by the [link calculation](links.md#2-exact-integration-series), with lower coefficients computed recursively. In particular the top two powers in $m$ and the full constant term in the formal rank are known for every order:
$$
 [m^{2k}]e_{2k}=\frac1{2^{2k}(2k+1)!},\qquad
 [m^{2k-1}]e_{2k}=\frac{kn}{2^{2k}(2k+1)!},\qquad
 e_{2k}\big|_{n=0}=\frac{m^{2k}}{2^{2k}(2k+1)!}.
$$
Rank zero denotes polynomial evaluation.

## 1. Total degree and reflection on symmetric powers

Take the [two-input recursion](links.md#1-which-terms-enter-the-recursion) at $h=2k$ on the split $(1,h-1)$ with tests $X=E_{12},Y=E_{21}$. The trial result is $h!e_h\rho([X,Y])$ by the three-input identity. At these degrees the two trial tree contacts vanish. Every remaining graph has $v$ trivalent vertices, $l$ Wilson slots, $e$ edges and $h_0=e-v$, positive even. The total derivative degree is $h-h_0$. The graph is connected and
$$
 v+l=2h_0+2,\qquad l\le h_0+1\le v .
$$
Every edge meets a bracket. Hence scalar corrections to the full matrix pairing give zero.

Evaluate on the symmetric tensor with every entry the first basis vector. Divide by the bracket entry $m$. If a term in the product of the $l$ actions uses $d$ distinct tensor positions, the assignments of any fixed partition of the slots give a factor
$$
 \frac{m(m-1)\cdots(m-d+1)}m .
$$
At each occupied position take the ordered subword of the matrix units and close it into a cyclic trace with its closing label fixed to 1. Close the two open tests with a single extra edge carrying $E_{12}$ at one end and $E_{21}$ at the other. Expand each bracket trace into its two cyclic orders. On the resulting oriented ribbon graph there are $v+d$ vertices and $e+1$ edges. If $g$ is the genus after capping all boundary circles, there are $h_0+3-d-2g$ circles. At least two are fixed since the test edge carries distinct labels on the two strands. If those circles coincide the term vanishes. Every free circle gives $N$. Thus the total degree in $m,N$ of the color after division is at most
$$
 (d-1)+(h_0+1-d-2g)\le h_0 .
$$
This proves inductively that $e_h$ is polynomial of total degree at most $h$, since the lower insertions have degree at most $h-h_0$. The scalar integrals are independent of both integers.

The reflection $m\mapsto -N-m$ is exact. Realize the symmetric powers together on the polynomial algebra in $x_1,\ldots,x_N$. The action is $\rho(T)=\sum T_{ij}x_i\partial_j$ and the Euler operator $D=\sum x_i\partial_i$ has eigenvalue $m$ in degree $m$. Replace all previously determined polynomial coefficients by their values at $D$. The trial Ward identity holds on the entire polynomial algebra, including constants because all the actions vanish there. It is therefore an identity of polynomial differential operators. For example faithfulness follows by applying such an operator to the generating exponential in the $x_i$ with formal parameters.

Apply the algebra automorphism $x_i\mapsto\partial_i,\ \partial_i\mapsto-x_i$. It sends $D$ to $-N-D$ and $\rho(T)$ to $\rho(-T^{\mathsf T})$ on traceless matrices. The map $T\mapsto -T^{\mathsf T}$ preserves both the bracket and the trace pairing. Inductively the lower coefficients are invariant. Thus the transformed trial identity has exactly the original left hand side with the two transformed tests. Subtracting its value from the original identity on these tests gives
$$
 e_h(N,D)=e_h(N,-N-D)
$$
on all positive degrees, hence identically as polynomials. This holds for every $N\ge2$. Completing the square in $m$ now shows that the answer is polynomial in $N$ and $m(m+N)$, equivalently in $N$ and $A$, with weighted degree at most $h$ when $A$ has weight two.

## 2. Why the exterior calculation uses negative rank

To compare both powers at fixed $m$, contract the whole trial operation against a final represented bracket, pair the two test labels with the two inputs of this bracket using the inverse trace, and take the trace on the power. Divide by the same contraction on $\rho([X,Y])$. The denominator is nonzero at every nontrivial power. Indeed on an orthonormal compact real basis for the negative trace form it is a nonzero signed sum of squared norms of represented brackets. Scalar labels at either input die in the final bracket.

The trace on a symmetric or exterior power is the tensor trace with the average of all slot permutations, weighted by $1$ or by the sign, respectively. Fix a permutation $\sigma$ with $c$ cycles. For each choice of tensor positions the Wilson letters form one cyclic word per cycle, counting an empty word as a free $N$. The contracted graph now has $v+1$ bracket triples and $e+3$ paired edges. The number of boundary circles has parity
$$
 (v+1)+c+(e+3)\equiv c\pmod 2
$$
by the Euler formula on each closed orientable component, since $e-v=h_0$ is even. An empty word also contributes its single circle. For the denominator there are two triples and four edges, giving the same parity. Thus replacing $N$ by $-N$ in the ordinary tensor trace multiplies each summand by $(-1)^c=(-1)^m\operatorname{sgn}\sigma$. The common $(-1)^m$ cancels on division. The lower insertions already transform in the same way by induction. The division may be carried out after polynomial continuation because both trace identities hold for arbitrarily large positive $N$ at each fixed $m$.

This proves $e_h^{\wedge}(N,m)=e_h^{\rm sym}(-N,m)$ at every nontrivial exterior degree. In particular $m=1$ is unchanged under $N\mapsto -N$. In variables $n,A$ this says that the part odd in $n$ vanishes at $A=1$.

## 3. The formal constant rank comes only from paths

Use the unsigned symmetric test of Section 1. Fix a partition of its Wilson slots, before multiplying by the falling factorial. At $N=0$ let every free circle choose label 1 or 2 with weights $+1,-1$. Their sum is zero as required. The actual sign factor is $(-1)^{c_2-1}$, where $c_2$ counts all label-2 circles including the one fixed by the test edge. Every other fixed circle has label 1.

Apply the [ordinary circle involution](../../../../notes/reviews/2026-12-13-zero-rank.md#an-ordinary-matrix-cancellation). At the first monochrome triple reverse its cyclic order. The commutator changes sign. If the label is 2 the connections change by a three-cycle, so $c_2$ has the same parity. Otherwise all triples use exactly one diagonal and two opposite off-diagonal units. At the first internal diagonal edge interchange $E_{11}$ and $E_{22}$ at both ends and reverse both cyclic orders. The two commutator signs cancel while two outgoing label-2 strands are transposed. Hence $c_2$ changes parity. This works also on the circle through the fixed test edge. The external matrix entries stay fixed in both involutions.

In a surviving term every triple must use one diagonal leg at a Wilson slot, because the tests are off-diagonal. Thus $v\le l$, forcing $v=l=h_0+1$. All Wilson letters are diagonal, hence $E_{11}$ on every occupied position. The bulk graph is a path between the two tests. Now each Wilson letter can be assigned independently to any tensor position, giving exactly $m^l$ before division. For the path with triples
$$
 (X,c_1,b_1),\quad (b_{i-1},c_i,b_i)\quad(2\le i<v),\quad
 (Y,c_v,b_{v-1})
$$
the resulting color after division is $m^{h_0}$. Indeed each of the first $v-1$ brackets with $E_{11}$ supplies a minus on $X$ and the last supplies a plus on $Y$. The number $v-1$ is even. Changing a triple convention changes both scalar and color signs.

The coefficient of $m^{h_0}$ in a general color has exactly this same specialization. Total degree bounds force it to be independent of $N$. By induction $e_h(0,m)$ is a single monomial of degree $h$, because every lower derivative coefficient at rank zero is a single monomial of its derivative degree. It remains to find this coefficient.

## 4. Leading coefficient from the full crossing

Take a symmetric power of degree $m$ against the defining line and evaluate the crossing on the tensor all of whose letters are the first basis vector. Use $x=\hbar/z$, with $z$ the physical spectral difference. At fixed $N$ and crossing angle we compare the coefficients of $m^j x^j$ for every $j$. This is a formal coefficient calculation.

Consider one connected component of the graph of propagators, with $a,b$ attachments on the two lines, respectively, and $w$ internal vertices. It must meet both lines by the [one-line exterior bound](README.md#1-coordinates-and-signs). Its bare crossing order is
$$
 (w+a+b)/2=a+b-1+L,
$$
where $L$ is the number of independent cycles. Its dependence on $m$ before derivative insertions has degree at most $a$, by counting distinct occupied tensor slots. For several components the degree bound is the sum, and equality requires all first-line letters to occupy distinct positions even across components. A first-line derivative of order $r$ can increase the degree by at most $r$. Second-line derivatives contribute no powers of $m$. Thus the degree at each order is at most that order, and equality requires each component to be a tree with $b=1$ and no second-line derivatives.

With all first-line letters on distinct tensor positions their colors are evaluated on the same matrix $E_{11}-I/N$ by the inverse trace. Root a tree at its sole second-line endpoint. Any tree having a bulk vertex contains a deepest bracket joining two identical matrices. Its leading color vanishes. Only direct exchanges remain. They each give color $1-1/N$ after extracting the top power of $m$. These are diagonal matrices also on the second line. The sum over all pairings and first-line derivative choices therefore exponentiates. In detail, label the $d$ exchanged edges before ordering either set of endpoints. All chambers on both lines cover the independent positions once. Removing the labels gives $1/d!$, and distinct tensor assignments have top coefficient one. The integrated [single exchange](../README.md) is $1/z$, with $r$ first-line derivatives giving $r!/z^{r+1}$ for even $r$. Consequently the series of the highest coefficients is
$$
 \exp\left((1-1/N)\sum_{r\ge0,\ r\ \mathrm{even}}
      r!\,[m^r]e_r\,x^{r+1}\right).
$$

On the other hand, the [proved crossing product](../powers/README.md#4-constructing-the-solution-on-tensor-slots) acts on these letters by the product of the defining highest values at arguments
$$
 z+\hbar\left(i-\frac{m+1}2-\frac{N\theta}{2\pi}\right),
 \qquad 1\le i\le m .
$$
In the logarithm of one defining value the linear coefficient is $1-1/N$. Its term of order $s$ after shifting and summing over $i$ has degree at most $j-s+1$ in $m$ at order $j$. Only $s=1$ can give degree $j$. The constant angular shift does not affect this degree. For $j\ge1$,
$$
 [m^j]\sum_{i=1}^m\left(\frac{m+1}2-i\right)^{j-1}
 =\int_0^1(1/2-t)^{j-1}\,dt
 =\begin{cases}
  1/(j2^{j-1}),&j\text{ odd},\\
  0,&j\text{ even}.
 \end{cases}
$$
This follows by expanding the power and using the leading coefficient $1/(b+1)$ in the sum of the first $m$ powers $i^b$, from finite differences. Extraction of the highest degree at each order respects products and hence logarithms by the degree bound. Comparison gives
$$
 [m^r]e_r=\frac{1}{2^r(r+1)!}\quad(r\text{ even}).
$$
The crossing argument uses the ordered integrals through the two proved return equations. It assumes no externally given formula for the line coefficients.

### An identity for individual path families

Write $W_v(j_1,\ldots,j_v;p,q)$ for the sum of the oriented scalar integrals over every ordering of the Wilson attachments on the path of Section 3. The attachment derivatives are listed by vertex and the test powers are $p,q>0$. At $h=p+q$ positive even the exact identity is
$$
 \boxed{\displaystyle
 \sum_{\substack{v=3,5,\ldots,h+1\\j_i\ge0\text{ even},\ \sum_i j_i=h-v+1}}
 W_v(j_1,\ldots,j_v;p,q)\prod_{i=1}^{v}\frac1{2^{j_i}(j_i+1)!}
 =\frac{1}{2^h}\left(\frac1{h+1}-
 \frac{\mathbf1_{p,q\ \mathrm{even}}}{(p+1)(q+1)}\right).}
$$
Indeed use the full two-input identity at this split and extract the top power $m^h$ after division by the bracket entry. Section 3 leaves only paths with the indicated positive color. There is no path stabilizer fixing the two ordered tests. The two tree terms are $p!q!e_p e_q-h!e_h$, giving exactly the right hand side after moving them across the equality. In particular the bare unordered five-vertex path vanishes at split $(1,3)$ and equals $-1/720$ at split $(2,2)$, on subtracting the [closed three-vertex terms](links.md#5-the-bare-fourth-order-difference).

## 5. Interpolation, example and sharpness of the color count

Subtract the known top term. By the formal rank-zero calculation the remainder is divisible by $n$. At $A=1$ it is even in $n$. Its weighted degree is at most $2k$, so the displayed form in the theorem follows by separating the even and odd parts in $n$.

To prove uniqueness from the stated samples, take the difference of two possible remainders. At fixed $n$ the degree in $A$ is at most $k-1$. The symmetric data at $N=2k$ give $k$ distinct arguments $A=m^2+2k(m-1)$, hence the difference vanishes identically there. At $n=-2k$ use the exterior data and the common $m=1$ value. The $k$ arguments $m^2-2k(m-1)$ are distinct for $1\le m\le k$. Thus the difference is divisible by $n^2-4k^2$. The quotient has weighted degree at most $2(k-1)$, still vanishes at $n=0$, is even at $A=1$ and vanishes on every lower sample. Induction proves uniqueness. The number of free monomials is $k(k+1)/2+k(k-1)/2=k^2$, so the sampling matrix is square and invertible.

For example set $e_4=A^2/1920+a n^2+b n^2A+c n^4+d n(A-1)$. Form a column $R$ from $e_4-A^2/1920$ at $(N,m,\varepsilon)=(2,1,1),(4,1,1),(4,2,1),(4,2,-1)$ in that order, where $\varepsilon$ is the sign of the power. Then
$$
 \begin{pmatrix}a\\b\\c\\d\end{pmatrix}
 =
 \begin{pmatrix}
 1/3&-1/21&-1/224&1/32\\
 0&3/112&1/224&-1/32\\
 -1/48&1/192&0&0\\
 0&-1/7&1/56&1/8
 \end{pmatrix} R .
$$

There is a useful check on the dimension statement before integration. Antisymmetrize the two matrix tests on **each** graph, taking half the difference. This does not change the total two-input coefficient since it is a represented bracket. For any given graph the alternating color on a signed power is itself a multiple of the represented bracket by the [two-input strand argument](../powers/README.md#1-the-two-input-contact-on-one-power). The preceding rank and reflection arguments apply to each such color. Without fixing the top coefficient, they allow $k^2+1$ independent polynomials. At orders two and four these bounds are attained already among the nonexcluded ordered graph colors.

[Exact check](degree.py) · [Receipt](degree.json)

~~~sh
python3 -B degree.py | cmp - degree.json
~~~

The check computes disjoint index circles directly on each ribbon permutation with one mark per occupied position. It compares with signed tensor contraction, including both powers on an independent set. Of 681 fourth-order representatives, 576 pass the radial and two-slot exclusions before testing color. The first five independent alternating colors occur at indices $0,1,2,3,78$ in the zero-based enumeration in [links.py](links.py). In the columns $A^2,n^2,n^2 A,n^4,n(A-1)$ their rows are
$$
 \begin{pmatrix}
 1&-1/2&0&0&-1\\
 1&1/2&0&0&1\\
 1&3/2&0&0&-1\\
 1&1/2&1/2&0&-1\\
 1&-3/2&2&1/2&1
 \end{pmatrix}.
$$
The program also checks the sampling determinant through order twelve and the midpoint power calculation through exponent sixty. The dimension here concerns polynomial colors and the interpolation problem. Additional integral identities may relate the actual samples. The four complete order-four numbers have not been evaluated separately.
