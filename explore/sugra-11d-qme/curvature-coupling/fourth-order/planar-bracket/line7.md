# The first marked four-loop response of the M2 line

Use the rank-one [ordered Wilson identity](interval_all.md) on two time-independent holomorphic ghost jets. For exponential generators $T(p),T(q)$, take the symmetric length-one coefficient at $s^7 [p,q]^{15}T(p+q)$. Here $s=\lambda g$, $d=-\operatorname{tr}(M^2)/2$, $V=(\operatorname{tr}M^3)^2$ for traceless normal matrix $M$, and [triality](triality.md) gives $\sigma_2=24sd$, $\eta=\sigma_3$, $\eta^2=-1536s^3V$. Write $u_6=[V^2]c_6$ and $u_7=[dV^2]c_7$ for the [bulk coefficients](projections.md). The outer brackets extract coefficients.

Subtracting the [linear projection of the M2 commutator](line_six.md) from the bulk coefficient gives the full ordered interval contribution
$$
 dV\left(
 -\frac{2555923942591}{99602576238911996250}d^3+
 \left(u_7-\frac{3246181927}{25191752483475703125}\right)V
 \right).                                                     \tag{1}
$$
Indeed the common Moyal coefficient is $3d^7/14014000$. The two $d^4 V$ coefficients are $-97767466371161/1992051524778239925000$ and $-2328257/99423549225000$. The $dV^2$ line coefficient is
$$
 \frac{24\cdot1536^2}{(15!)^2}
 [\sigma_2\eta^4 t_{0,0}][t_{15,0},t_{0,15}]
 =\frac{24\cdot1536^2}{(15!)^2}\frac{19477091562}{5005}.
$$

## Effective projection on pairs

In the [projection on symmetric pairs](quadratic-projection.md), $u_{1,2}$ multiplies $\sigma_2\eta^3P^{12}$. Here $P^l$ applies the $l$th power of $\partial_x\otimes\partial_y-\partial_y\otimes\partial_x$ and multiplies. The two-input matching condition is
$$
 \boxed{\displaystyle
 \frac{589824}{455}u_{1,2}
 =u_7-\frac{u_6}{20}
 -\frac{86662038521659}{537037779442735039218750}.}              \tag{2}
$$
This projection fixes single modes and kills symmetric words of length at least three. It does not define a representation. Equation (1) retains the Wilson intervals, with no such projection of higher words before forming the ordered product.

To derive (2), take the symmetric pairs in $[t_{15,0},t_{0,15}]$ at $\sigma_2^i\eta^3$. The [two quantum recursions](quantum.md) give the following contractions before dividing by $(15!)^2$.
$$
 \begin{array}{c|c|r|r}
 i & l & \text{contraction with }P^l & \text{on exponentials} \\ \hline
 0&6&2075949388800/11&5297/47996008220160000\\
 1&4&80727426360/11&10678231/2488113066133094400000
 \end{array}
$$
Only pairs of labels $(j,l-j),(l-j,j)$ survive at the origin. Their contraction is $(-1)^{l-j}l!j!(l-j)!$. The [log](line7.log) lists all seven entries. The chamber calculation and the ordered Baker–Campbell–Hausdorff calculation agree on all 38 retained terms at degree fifteen, including the single modes. A factor $t_{0,0}$ survives as a spectator or gives zero in a bracket, so terms with this factor can be dropped for these positive-power contractions. All $\sigma_2$ degrees are nonnegative. Bracketing one slot in an ordered word cannot decrease length. The two commutations in the change of basis can decrease length by at most two, so initial lengths through four suffice. In the chamber merge, input lengths $a,b\ge2$ give length at least $a+b-3$, so $a,b\le3$ suffice. The remaining adjoint actions preserve or increase length.

For the earlier $u_{0,2}$ and the new $u_{1,2}$ the [triangle moments](endpoint.md#arbitrary-determinant-power-and-choice-of-basis) are respectively $10!/(2\cdot16!)=1/11531520$ and $12!/16!=1/43680$. Using $u_{0,1}=1/3432$ and $u_{1,1}=2089/399072960$ in the table gives
$$
 \begin{aligned}
 u_6 &=\frac{33697864}{23728495274859375}
       +1536^2\frac{u_{0,2}}{24024},\\
 u_7 &=\frac{41598523069637}{179012593147578346406250}
       +24\cdot1536^2\left(\frac{u_{0,2}}{11531520}
                       +\frac{u_{1,2}}{43680}\right).
 \end{aligned}
$$
Eliminating $u_{0,2}$ gives (2). Equivalently, the [soft-frame equation](projections.md#the-remaining-two-coordinates) for the marked four-loop sum $K_7$ implies
$$
 [\tau^3]K_7+\frac{3538944}{13}u_{1,2}
 =-\frac92u_6-\frac{28162329006095474093}{24399310499786331068803593750}.
$$

## Two folded cycles

Take $[p,q]=1$ and keep $\sigma_2\eta^4$. For $h$ folded cycles with $L$ probes, the graph costs $\eta^h$ before insertions. The triangle at $h=1$ is symmetric in its two probes, so its projection to one letter vanishes. For $h=2$ use the [ordered square and tree measures](endpoint.md#heat-integral-and-signs). Let $S_k$ sum the $k$th powers of all bulk vertex areas, and let $W_{L,j,i}$ denote the coefficient of $\eta^j\sigma_2^i$ in the [ordered word projection](interval_four.md#word-projections). Its degree in each coordinate is $L-1+3j+2i$. The same adjacent swaps apply, subtracting the $\sigma_2$ power of the replacement at each step. In particular
$$
 W_{2,2,1}(x,y)=\frac{61[x,y]^9}{73156608000}.
$$
For three letters the degree-ten polynomial $W_{3,2,1}$ has 54 nonzero monomials. The [replay](marked_interval.py) checks adjacent differences, reversal and the cyclic sum.

The [two-loop bulk corrections](endpoint.log) at $\eta^2$ and $\sigma_2\eta^2$ have coefficients $323/1037836800$ and $6200209/(45831035250\cdot1536\cdot24)$. After extracting the product of bare vertex areas, the five insertions are
$$
 \begin{aligned}
 &\frac{6200209 S_8}{45831035250\cdot1536\cdot24}W_{L,0,0}
 +\frac{323}{1037836800}
 \left(\frac{S_2 S_6-S_8}{24} W_{L,0,0}+S_6 W_{L,0,1}\right)\\
 &\hspace{2cm}+ \frac{S_2}{24}W_{L,2,0}+W_{L,2,1}.
 \end{aligned}
$$
The subtraction $-S_8$ excludes coincident sites. Summing the [three square and six tree entries](marked_interval.log) with signs $+,-$ respectively, then multiplying by $24\cdot1536^2$, gives the following contribution to $u_7$,
$$
 \frac{2918579892751891295903}{23313541182545839336241833828125}.  \tag{3}
$$

## Two series-parallel pairs

At $h=4,L=2$ the Moyal term of the projected pair supplies a ninth area alongside the eight bulk areas. Thus the marked integrand is the unmarked integrand multiplied by the sum of all nine squared areas divided by $24$. In the [two-arm chart](interval_sp.md#chart-and-currents) with $\beta=t+yr$, the sum of squares is
$$
 \begin{aligned}
 D_1^2+D_2^2+D_3^2+D_4^2+x^2(m-n)^2
 \big[&c^2(\beta^2+(\beta-1)^2)\\
      &+b^2\{v^2(r^2+(1-r)^2)+(1-v)^2\}\big].
 \end{aligned}
$$
The product of the five areas other than $D_1,\ldots,D_4$ is
$$
 c^2 b^3 x^5(m-n)^5 v^2(1-v)r(1-r)\beta(\beta-1).
$$
In particular $r(1-r)$ enters once. For a monomial $\beta^j$ integrate $t$ first,
$$
 \int_0^{1-y}(t+yr)^j\,dt
 =\frac{(1-y(1-r))^{j+1}-(yr)^{j+1}}{j+1}.
$$
Integrate in $r$ with weight $r(1-r)$, including $r^2+(1-r)^2$ only in its marked term. At zero insertion this reproduces each [unmarked integral](interval_sp.log) by an independent order of expansion.

The [angular moments](interval_sp.md#moments) with an extra $v^j$ use $-\partial_\kappa(I_{4+j}-2I_{5+j}+I_{6+j})$ for $j=0,1,2$. A monomial $a^i c^k b^l$ multiplying the old density shifts the $a$ beta integral to $B(i+1,9/2+k)$ with $B$ the Euler beta function. For a subsequent power $y^j$, the remaining $X=1-b$ integral is
$$
 \int_\kappa^1 X^{3+i+k-j}(1-X)^{5+l}\,dX,
 \qquad \kappa=(1-b)y,\qquad j\le i+k+3.
$$
Expanding in $1+\sqrt\kappa$ leaves rationals and $\log 2$. The logarithm cancels in each of the four groups of marks separately on each shape. Including both graph divisors, the [two integrated shifts](marked_interval_sp.log) contribute to $u_7$
$$
 \frac{8609551614249634170563887}{12054462302181259613854264612236187500}.    \tag{4}
$$

## A consequence independent of the marked bulk integral

At $h=3,L=2$ the single-mode projection of a pair vanishes at odd $\eta$ power. By the [graph census](interval_four.md#absolute-convergence-and-census), the terms left after (3) and (4) have $h=3$ with $L=3,4$ or $h=4$ with $L=2,3,4,5$. There are $6+1$ and $42+37+13+1$ such graph entries, respectively, before expanding their marks. Their sum in $s^7 d V^2$ units is fixed by (1),
$$
 u_7-\frac{15355053755813524661829695699}{60272311510906298069271323061180937500}.
$$
Subtract $589824u_{1,2}/455$ from this sum. Equation (2) gives exactly
$$
 \begin{aligned}
 &\frac{u_6}{20}+\frac{86662038521659}{537037779442735039218750}
  -\frac{15355053755813524661829695699}{60272311510906298069271323061180937500}\\
 &=\frac{114721717942924929769431949188459559297}{1443856706861266429303877472443401125000000}
 -\frac{797704860384712945817527}{99087907713841794908160000000}\pi^2 .
 \end{aligned}
$$
The [bounds for the unmarked bulk value](soft_distinct.md) put this difference strictly between $4060211758/10^{20}$ and $4060211759/10^{20}$. It is transcendental. Thus the remaining ordered intervals and the new effective pair coefficient cannot both be algebraic, independently of the value of $u_7$. This is a constraint on two descriptions of a line response. It imposes no new relation on the couplings.

## The complete interval sum

The [marked bulk calculation](marked-four.md) now fixes $u_7$.
The coefficient of $dV^2$ in (1), the effective pair in (2) and
the sum of the other 100 entries after (3) and (4) are all positive
and transcendental. The [exact values](marked_line.log) obey
$$
 \begin{aligned}
 30421780470&<10^{20}\left(u_7-\frac{3246181927}{25191752483475703125}\right)<30421780471,\\
 1062343056911&<10^{25}u_{1,2}<1062343056912,\\
 17831539917&<10^{20}\left(u_7-
 \frac{15355053755813524661829695699}{60272311510906298069271323061180937500}
 \right)<17831539918 .
 \end{aligned}
$$
The last value is inferred from the ordered identity for the sum.
It does not give the 100 individual integrals.

On the [real normal family](line_six.md#real-normal-backgrounds)
$d=1$, $V=9t^2$, the positive root of (1) is
$$
 V_*=\frac{2555923942591}{99602576238911996250}
       \left(u_7-\frac{3246181927}{25191752483475703125}\right)^{-1},
 \qquad 843514837979<10^{10}V_*<843514837980 .
$$
It is transcendental. The two bulk zeros lie in $(4,5)$ and $(108,109)$
and are transcendental since the coefficient of $\pi^2$ in $c_7$ is
nonzero at algebraic $V\ne0$. The symmetric single-mode zeros are
algebraic and lie in $(9,10)$ and $(172,173)$. At $V_*$ both coefficients
are strictly negative and equal. The [degree-thirteen](line_six.md#real-normal-backgrounds)
Wilson term changes sign in $(304,305)$, so on $85\le V\le304$ the
degree-fifteen term is positive and the degree-thirteen term negative.

Omitting only the new soft term in the recursion replaces $u_7$ by
$u_7+[\tau^3]K_7/210$. The degree-fifteen bulk coefficient at $V=109$
and Wilson coefficient at $V=100$ would both be negative. With the
full contact both are positive. These examples use real $M$ and
allow complex line parameters. For three real nonzero $\epsilon_i$
with sum zero, $\sigma_2>0$ and $V/d^3=-9\sigma_3^2/\sigma_2^3<0$.
In this case both interval corrections divided by $d^6,d^7$ respectively
are strictly positive by their two coefficient signs.

## Replay

Use python-flint, SymPy and NetworkX with the existing [line](line_six.log), [two-loop](reduced.log), [pair](quadratic_projection.log), [bulk](soft_distinct.log) and [soft-frame](projections.log) records.
~~~sh
set -eo pipefail
python3 -IB interval_sp.py | cmp - interval_sp.log
python3 -IB interval_balance.py | cmp - interval_balance.log
python3 -IB marked_interval.py | cmp - marked_interval.log
python3 -IB marked_interval_sp.py | cmp - marked_interval_sp.log
python3 -IB line7.py | cmp - line7.log
python3 -IB marked_line.py | cmp - marked_line.log
~~~
