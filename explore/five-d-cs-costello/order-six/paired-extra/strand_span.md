# Sharp logarithmic span on a sixth-order assignment

Take a product of [paired strand simplices](sweep.md#simplex-decomposition).
Let $A$ be the part passing **one** inequality (1) of the
[bypass test](strand_bypass.md#the-bypass-inequality). Use uniform
probability measure on the entire product. For every polynomial $P$
with rational coefficients in the strand masses,
$$
       \mathbb E[P\mathbf1_A]\in
       \mathbb Q+\mathbb Q\log2+\mathbb Q\log3+\mathbb Q\log5.
$$
The span is sharp even for four powers of the signed area test on
a single pair of simplices occurring in the sixth-order calculation.

## Arbitrary moments

Expand into monomials and use the gamma shape shifts of
[the conditional moment formula](strand_condition.md#shifting-the-gamma-shapes).
Any nonnegative integer shifts are allowed. They may increase the
orders of the poles of the two rational Laplace transforms but the
possible scales remain $1,4,9,16,25,36$. In the
[beta integral](strand_bypass.md#four-independent-sums)
the parameter $L$ is a product of two such scales. The Laurent
calculation gives a rational number plus a rational multiple of
$\log L$. The factorials from the mass moments are rational.
Factoring all $L$ proves the assertion for arbitrary degrees.

The four displayed numbers are linearly independent over the rationals.
Indeed clearing denominators and exponentiating a relation gives
$e^n$ rational for an integer $n$. For $n>0$ this is impossible.
Put $p_m(x)=x^m(n-x)^m/m!$. All its derivatives at $0,n$ are integers
by the Taylor expansions. Repeated integration by parts shows that
$\int_0^n e^x p_m(x)\,dx$ is an integer combination of $1,e^n$.
It is positive and bounded by $ne^n(n^2/4)^m/m!$, tending to zero.
Rationality would give a common denominator, a contradiction.
Negative $n$ follows by inversion. For $n=0$ use uniqueness of
prime factorization.

## One cell with four independent values

Use graph 3871 on core 59 with momentum order $(0,1,2,3)$, entry 8471
from zero in the [physical rows](../paired/pending.jsonl). The
single-trace weights of powers zero, two and four are $192,408,8$.
In the [edge order](strand_span.json) take orientation codes
$100787,250838$, with a one bit retaining the listed direction.
Each orientation has exactly one simplex.
Their reciprocity signs are $-1,0$. At every split cut the first
strand, obtaining the first simplex in each orientation.

Among the 57 eligible pairs of sets take
$$
     E=\{15\},\qquad F=\{1,5,13,16,17\}.
$$
The two lists of [strand roles](strand_condition.md#shifting-the-gamma-shapes)
are $(7,2,1,3,5,3,0)$ and $(0,0,7,1,0,0,0)$. Role zero enters the
numerator, seven is unused and a role between them contributes its
square to the denominator. These give the bypass indices 33865 and 13.
The signed area $Z=x^tCy$ uses the signs of the
[original sweep](sweep.md#removing-a-certified-fraction-from-each-product).
Here the entry sum of $C$ is 44 and its minimum is negative, so the
simplex pair reaches the mixed-cell test.

Form the four rows of coefficients of
$\mathbb E[Z^j\mathbf1_A]$ in the displayed order $1,\log2,\log3,\log5$,
for $j=0,1,2,3$. The [exact calculation](strand_span.py) expands
each power over multisets of matrix entries and combines by the
shifted shape vectors. The first row is
$$
 \left(-\frac{27022727435}{24461180928},
        -\frac{524288}{229635},
        \frac{387420489}{1342177280},
        \frac{19073486328125}{12328435187712}\right).
$$
All four rows are in the [receipt](strand_span.json). Their determinant is
$$
 \frac{45178125557781648300722115478515625}
      {66460931046318954698375726949728256}\ne0 .
$$
The conclusion is about individual bypass regions. For this cell 22
other tests exclude a larger fraction. No assertion is made that the
same logarithms survive intersecting all necessary tests or integrating
the signed physical density.

## An open set with nonzero physical density

The same simplex pair contains an open set of actual electrical currents
with nonzero [geometric kernel density](../logarithmic/count.md#a-signed-determinant-as-a-zero-count).
In the specified edge order take the resistances
$$
 t=(11,200,3,3,32,13,18,3,46,54,11,7,7,106,1,37,55,8,3).
$$
For each direction let $P$ be the edge-by-path matrix with entries
$0,\pm1$ according to signed traversal. Use as cycle matrix $R$ the
six differences of horizontal paths from the first, transposed.
Columns $0,1,3,4,6,11$ have determinant of absolute value one, so
these six circulations form an integral basis. Write
$G(v)=R\operatorname{diag}(v)R^t$, $U=\det G(t)=1819627283535$.

Compute $m=\operatorname{adj}(P^t\operatorname{diag}(t)P)\mathbf 1$
in each direction. These seven integers are strictly positive, with
respective minima $82384566,6468119610$. For $\sigma=\sum_i m_i$ the
path masses $m/\sigma$ give unit flow with all seven path drops equal,
hence Kirchhoff's law. The area test at these masses gives precisely
$-1185429255734/606542427845$. The two matrices
$R\operatorname{diag}(Pm)/\sigma$, stacked, give a matrix $J$ with
an invertible minor on columns $0,\dots,9,11,12$. By differentiating
the voltage equations the joint derivative in cycle coordinates is
$J$ times an invertible left factor with two blocks $-G(t)^{-1}$.
Its rank is twelve even fixing $t_{18}=3$, proving the open image
assertion by the submersion theorem.

Use columns of the minor as pivots. Lift the other six free
coordinate vectors in order to $v_1,\dots,v_6\in\ker J$ with
$(v_i)_{18}=0$. The skew matrix of two-forms
$$
 \Omega(v,w)=G(v)G(t)^{-1}G(w)-G(w)G(t)^{-1}G(v)
$$
satisfies
$$
 \operatorname{Pf}(\Omega)(v_1,\dots,v_6)
 =\frac{6189398916623210962049476453897831057408}
 {45455243214936191813066825193114416200851855}.
$$
The replay uses the fifteen pairings of matrix indices and the
$6!/2^3$ signed shuffles of the argument pairs with each pair
in increasing order. The lifted basis change has determinant of
absolute value one. Multiplying this Pfaffian in absolute value
by the absolute minor of $J$ and dividing by $8U^{5/2}$ gives the
absolute density on that slice. Thus its product with $U^{15/2}$
is $2406931212460580505296365002935500800000$.
Continuity gives nonvanishing on a whole neighborhood.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B strand_span.py | cmp - strand_span.json
~~~
