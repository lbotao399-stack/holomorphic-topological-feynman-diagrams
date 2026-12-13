# Twenty exact period coordinates for arbitrary inputs at order six

In the [sixth-order convention](../README.md), divide by
$\mu^3=(\epsilon\pi\nu)^3$. Let $\mathcal P$ be the signed sum of
**all bare six-loop contacts and all four-loop contacts with either
one second-order or two first-order vertices**, including their cubic
coefficients, external alternation and original symmetry divisors. Use
the defining trace on traceless matrices and four incoming momenta
with sum zero.

The span of the corresponding colored densities at arbitrary positive
resistances has dimension **23** in the formal trace algebra. We compute
**20 independent coordinates of the integrated sum**. They include
the entire double-trace part and the full answer on commuting colors.
For four copies of the same real traceless diagonal matrix the sign,
after removing the alternating momentum factor, is positive for
$2\le N\le5$ and indefinite for $N\ge6$.

The [exact table](components.json) gives the result for arbitrary
colors up to three multiples of the cubic differential. These are
precisely the missing powers $N^2,N^4,N^6$ of the sixth-order cubic.
The identities apply to the indicated **combined** sum. They give
neither twenty separate graph evaluations nor the missing three
coefficients.

## 1. How to read the answer

Write $x=[p_0p_1],y=[p_0p_2],z=[p_1p_2]$ for momentum determinants.
Use the squared linear forms
$$
 U=(x+y-z)^2,\qquad V=(x+y+z)^2,\qquad W=(-x+y+z)^2 .
$$
The three matchings are indexed by the partner $m=1,2,3$ of slot
zero. For a rank power $d$ use the following trace tensor $L_{m,d}$.
If $\{j,k\}$ are the other two labels, put
$$
 L_{m,d}=
 \begin{cases}
 \operatorname{Tr}(X_0 X_j X_m X_k)+
 \operatorname{Tr}(X_0 X_k X_m X_j), &d\ \text{even},\\
 \operatorname{Tr}(X_0 X_m)\operatorname{Tr}(X_j X_k),&d\ \text{odd}.
 \end{cases}
$$
For matching one define the four cubics from
$$
 X=V^3-W^3,\quad Y=U(V^2-W^2),\quad
 Z=U^2(V-W),\quad T=VW(V-W),
$$
by
$$
 (D_1,B_1,C_1,S)=
 \left(-\frac{X+15Y+15Z}{32},\quad Y+Z,\quad Y+T,\quad Y-Z-T\right).
$$
Here $S=(U-V)(V-W)(W-U)$. For the other two matchings replace
$(U,V,W)$ successively by $(V,W,U)$ and $(W,U,V)$. The first three
columns each sum to zero over matchings and $S$ is unchanged.

In [components.json](components.json), take row $d$ starting at zero
and read its four entries as $\alpha_d,\beta_d,\gamma_d,\sigma_d$,
each pair $[r,s]$ meaning $r+s\pi^2$. Write $c_d$ for the coefficient
of $N^d$ in the sixth cubic after dividing by $\mu^3[p_0p_1]^6 f$,
where $f$ is the commutator trace. The complete formula is
$$
 \mathcal P =
 \sum_{d=0}^{6}N^d\sum_{m=1}^3 L_{m,d}
 \left[
   \big(\alpha_d+\mathbf1_{d\in\{2,4,6\}}c_d\big)D_m+
   \beta_d B_m+\gamma_d C_m+\sigma_d S
 \right].
$$
For example the $N^0$ row is
$$
 \left(\frac{394523}{64864800},\
       \frac{943601}{345945600},\
       \frac{1187}{16473600},\ 0\right).
$$
The correction to the first column is absent there because
[$c_0=-1/720$](../zero-rank/README.md) is included in the table.

The formula also reduces arbitrary inputs to the three unresolved
period sums on the original cyclic input alone. On that input only
the even rows of matching two survive and
$(D_2,B_2,C_2,S)=(64,-88,-152,0)$. For $d=2,4,6$ an equivalent
expression for the first column is therefore
$$
 \alpha_d+c_d=
 \frac{ [N^d]\mathcal P_{\mathrm{cyclic}}+88\beta_d+152\gamma_d}{64}.
$$
The four-loop part on that input is [known](../quadratic/assembly.json).
For $d=0$ subtracting it reproduces exactly
$-330357414695983/7945938000000+
(2998089548227/711659520000)\pi^2$ for the bare detector.

## 2. Why 23 is the sharp dimension before integration

All contacts here are homogeneous sextics in momentum determinants.
Indeed every independent geometric loop gives one determinant degree
from the paired holomorphic rows and a vertex of order $j$ supplies
$j$ more. The scalar heat and real Pfaffian factors have no source
dependence. With three independent incoming vectors the determinant
coordinates $x,y,z$ have no polynomial relation. The Klein four group
of double transpositions fixes each matching and each of the displayed
trace tensors. On the three linear forms squared in $U,V,W$, it acts
by changing any two signs. Thus the momentum exponents must have one
common parity, necessarily even in degree six. The quotient of the
permutation group permutes $U,V,W$ in exactly the same way as the
matchings. Alternation at matching one gives an antisymmetric cubic
under $V\leftrightarrow W$, with basis $X,Y,Z,T$. The displayed
change to $D_1,B_1,C_1,S$ is invertible. Even and odd trace tensors
are independent at formal rank. A directed cycle of four matrix units
isolates each single trace and two disjoint directed two-cycles
isolate each double trace.

The remaining restrictions come from the [original color archives](../census/README.md).
For an assignment let $v_m$ be its seven entries of powers $N^0$ through
$N^6$ with matching $m$, in the trace convention above. Reverse words
agree, and the rank parity follows for each assignment separately.
For the two kinds of four-loop decoration the vertex factors are
$-(10+3N^2)/20$ and $-N^2/4$. The [rank replay](rank.py) includes
these factors after removing the common $-1/20$. For every assignment,
write $a=\sum_m v_m$ and take any difference $b=v_i-v_j$. The script
checks
$$
 a_0=0,\qquad a_1=6a_2,\qquad b_0+b_1=0.
$$
The exact rational span dimensions are as follows.

| Original colors | Assignments | Sums | Differences |
|---|---:|---:|---:|
| Six loops | 4,420 | 5 | 6 |
| Four loops with one order-two vertex | 500 | 3 | 4 |
| Four loops with two order-one vertices | 2,250 | 4 | 4 |
| Both four-loop sectors | 2,750 | 5 | 6 |

These restrictions survive multiplication by arbitrary scalar functions
independent of rank, relabeling the matchings and addition. The common
column $S$ therefore has at most five coordinates. Each zero-sum column
has at most six. Explicitly, $\sigma_0=0$, $\sigma_1=6\sigma_2$, and
row one of the first three columns is the negative of row zero. This
gives the upper bound $5+3\cdot6=23$.

For a lower bound use just 23 original bare graphs from the
[minor certificate](rank.json), each with every resistance equal to
one. Compute the [signed density](../color-spans/README.md) on all 24
labelings for each of the following momentum tuples, for $k=1,2$,
$$
       ((1,0),(0,1),(k,k^2+1),(-k-1,-k^2-2)).
$$
If a labeling maps original slots to labels by $w$, the matching of
slots $0,i$ goes to that of labels $w(0),w(i)$. Use its tensor with
the permutation sign. Drop the square root, heat scalar and symmetry
divisor common to the whole row. The 42 columns run first by input,
then matching, then power. The listed $23$-column minor is
$612815597$ modulo $1000000007$, with every denominator checked
nonzero. Consequently the rational minor is nonzero. The replay uses
the [same exterior kernel](../color-spans/values.cpp) with its source
array supplied as an argument instead of hard-coded. This proves
sharpness even at a common unit point. It does not require any
linear independence between integrated periods.


## 3. Determining the twenty integrated coordinates

Use the [all-input local equation](../../order-five/README.md#why-the-finite-evaluation-determines-the-full-cubic)
in the formal trace algebra. In the convention where the sixth-order
differential has cyclic detector value $64$, it reads
$$
 \left(\sum_{d=0,2,4,6} c_d N^d\right)
 \sum_m L_{m,0}D_m
 =
 \mathcal P+\mathcal H .
$$
Here $\mathcal H$ is the sum of the tree brackets of lower couplings
and all decorated theta graphs, after division by $\mu^3$.

The tree formula can be checked directly. Pair $0,b$ against the two
remaining labels $c<d$. At orders $i,6-i$, put $\eta=(-1)^{i+1}$ and
$[ab]=[p_a p_b]$. The weight multiplying the color tensor is
$$
 \frac{(-1)^{b+1}}{1+\mathbf1_{i=3}}
 \left([0b]^i[cd]^{6-i}+[0b]^{6-i}[cd]^i\right).
$$
The trace contraction gives
$$
 L_{c,0}+\eta L_{d,0}
       -\frac4N\mathbf1_{i\ \mathrm{odd}} L_{b,1} .
$$
Indeed the ordered products at each end have relative sign $\eta$.
For the symmetric tensor the subtraction of the scalar matrix
contributes $-4/N$ times the separate traces. The negative of the
sum at $i=0$ is the differential. For example at matching one it is
$[02]^6+[13]^6-[03]^6-[12]^6=D_1$. At $i=1,2,3$ the cyclic detector
values before coupling factors are $34,-20,8$.

For explicit assembly, strip $\mu^j$ from an even coupling of order
$2j$ and $a\mu^j$ from an odd coupling of order $2j+1$, denoting the
remaining scalar by $k_i$ for order $i$. Here $a$ is the first-order
coupling, $k_1=1$ and $a^2/\mu=-N^2/4$. The tree multipliers for
$i=1,2,3$ are respectively
$$
 -N^2 k_5/4,\qquad k_2 k_4,\qquad -N^2 k_3^2/4 .
$$
For partitions $4,3+1,2+2,2+1+1,1+1+1+1$ the theta multipliers are
$$
 k_4,\quad -N^2 k_3/4,\quad k_2^2,\quad -N^2 k_2/4,\quad N^4/16 .
$$
The replay inserts the known [couplings through four](../../../../notes/5d-cs-all-orders/README.md),
the [fifth coupling](../../order-five/assembly.json) and all 1,548
[theta coefficients](../degree_4.json). To recover the cubics it
uses unsquared variables $u=x+y-z,v=x+y+z,w=-x+y+z$ and substitutes
$$
   x=(v-w)/2,\qquad y=(u+w)/2,\qquad z=(v-u)/2 .
$$
It checks the complete polynomial separately on every matching,
including reverse words and the double-trace terms, and reproduces
the independent tree and theta detector values. It then expands
$$
 -\mathcal H-\frac1{720}\sum_m L_{m,0}D_m
$$
in the four columns of Section 1. This is precisely the recorded table.
The differential columns at powers $2,4,6$ are independent members of
the 23-dimensional span. Therefore the equation leaves exactly these
three coordinates free among the linear identities considered here.
The twenty determined coordinates use the previously known constant
rank identity. There is no assumption of three free *physical*
parameters, since the remaining period sums still determine them.

## 4. A rank threshold on the Cartan subalgebra

Take all four colors equal to a real traceless diagonal matrix $H$.
Define
$$
 A(N)=\sigma_2N^2+\sigma_4N^4+\sigma_6N^6,\qquad
 B(N)=\sigma_1N+\sigma_3N^3+\sigma_5N^5 .
$$
The entire signed sum in Section 1 is then
$$
 \boxed{\mathcal P=3S\left(2A(N)\operatorname{Tr} H^4+
                    B(N)(\operatorname{Tr} H^2)^2\right).}
$$
Indeed each zero-sum matching column cancels, and the two single-trace
orientations have the same value. This identity holds also at the
small ranks with trace relations. For the compact form the result is
unchanged on replacing $H$ by $\mathrm i H$.

For $H\ne0$ denote the ratio $\operatorname{Tr}H^4/
(\operatorname{Tr}H^2)^2$ by $r$. The sum-zero condition and
Cauchy–Schwarz give $h_i^2\le (N-1)\operatorname{Tr}H^2/N$ for each
diagonal entry, hence $r\le (N-1)/N$. For $N=2,3,4,5$ the exact
bounds in [the replay](components.py) give
$$
  -A>0,\qquad 2(N-1)A+NB>0 .
$$
Thus the factor multiplying $3S$ is strictly positive on every
nonzero real diagonal at these ranks.

For $N\ge6$ all coefficients of each of the following three polynomials
in $N-6$ are strictly positive,
$$
 -A,\qquad 2A+(N-1)B,\qquad
 -2(N^2-3N+3)A-N(N-1)B .
$$
To certify the inequalities enclose $\pi=16\arctan(1/5)-4\arctan(1/239)$
by alternating sums of ten and eleven terms for each arctangent and
square the positive endpoints. Each polynomial coefficient is affine
in $\pi^2$, so taking the smaller endpoint value suffices. The
[receipt](components.json) lists the positive lower bounds multiplied
by $10^{12}$ and rounded down, starting with degree zero. In particular
$A<0$ and $B>0$. Equal numbers of $+1,-1$ and at most one zero give
$r\le1/(N-1)$, hence positive sign. The diagonal
$(N-1,-1,\ldots,-1)$ has $r=(N^2-3N+3)/(N(N-1))$, hence negative
sign. The coefficient is indefinite at every such rank.

There is a further arithmetic restriction on the zero set. Write
$A=A_0+\pi^2 A_1$, $B=B_0+\pi^2 B_1$ with rational polynomial
coefficients. The exact table gives
$$
 A_1 B_0-A_0 B_1=
 \frac{N^5\sum_{j=0}^3 d_j (N^2-4)^j}
 {13341352737444420648960000},
$$
where $(d_0,d_1,d_2,d_3)$ equals
$(326597246445902608,289666136279652920,78109238938658821,4428318172090626)$.
Thus $-B/(2A)$ is a nonconstant fractional linear function of
$\pi^2$ at any fixed integer $N\ge2$. It is transcendental. At
$N\ge6$ continuity supplies nonzero real diagonals with zero
coefficient, but none with all entries algebraic.

## Replay

Run from this directory with Python, python-flint, SymPy, the inherited
[exterior replay](../color-spans/README.md) dependencies and a C++17
compiler.

~~~sh
python -B components.py | cmp - components.json
python -B rank.py | cmp - rank.json
~~~

The [coordinate calculation](components.py) uses only the lower-order
data and the constant-rank theorem. The [rank calculation](rank.py)
uses positive points and exact rational and prime-field matrix arithmetic.
Neither re-evaluates any period.
