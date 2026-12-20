# Ordered screening periods for the highest root

Use the [neutral fusion labels](fusion.md) for $N,M\ge2$ coprime. Put
$$
 n=N-1,\qquad t=\frac{N}{N+M},\qquad p=-c',\qquad
 \frac p d=\frac N M,\qquad p^2=\kappa t .
$$
Place $p\mu$ at zero and $p\theta$ at one, where $\theta=e_1-e_N$. Write $a_i=\mu^i-\mu^{i+1}$ for $1\le i\le n$, and $a_0=M-\mu^1+\mu^N$. The $N$ affine labels are nonnegative integers of sum $M$. Let $r$ count the positive finite labels $a_i$ with $i\ge1$.

The ordered periods below give Ward functionals. The outgoing current tests on the allowed diagonal periods have rank at least $r-[a_0=0]$, with the bracket equal to one on the stated condition and zero otherwise. This is the [simple fusion multiplicity](fusion.md#a-segment-on-every-adjacent-pair). Every other allowed output has a period with nonzero top. [The universal bound](bound.md) and [the wall relations](walls.md) prove descent through all three simple quotients.

## Chambers

For output $\mu$ insert one charge $c'\alpha_i$ at each $u_i$, $1\le i\le n$. Set $u_0=u_{n+1}=1$ and $D_j=u_j-u_{j+1}$. The $k$th chamber is
$$
 1=u_0>u_1>\cdots>u_k>0,\qquad
 u_k<u_{k+1}<\cdots<u_{n+1}=1 .
$$
There is no ordering constraint between the two arms. With the positive real loads and the same orientation of the coordinate measure, the density is
$$
 f=\prod_{\substack{1\le i\le n\\\mathrm{screenings}}} u_i^{A_i}
   \prod_{\substack{0\le j\le n\\\mathrm{gaps}}}|D_j|^{B_j},
 \qquad A_i=-t a_i,\qquad B_j=-t .
$$
The two endpoint powers at one come from $\theta$ pairing with the first and last simple roots. At $n=1$ these multiply on the same variable. Consecutive roots pair to $-1$ and nonconsecutive ones pair to zero.

Use chamber $k$ for full descendants only if $a_k>0$. For a polynomial $P$ let $[P]$ be the column of moments with integrand $fP$ over all $n$ chambers, continued in their exponents. The excluded rows at $a_k=0$ are used first for auxiliary polynomial moments and then as [continued Verma functionals](walls.md#continuing-the-auxiliary-rows).

## Ward identities and continuation

For a fixed descendant matrix element the unintegrated Fock contractions multiply $f$ by a rational function. Its possible poles are at endpoints and adjacent collisions. In particular the screenings of nonconsecutive roots have no singularity when they cross. Individual primitives in the screening Ward identity may have additional poles there.

For each allowed $k$ first take $\operatorname{Re}t$ sufficiently negative for the given finite calculation. Hold $v=u_k$ on $(0,1)$ and bend the two ordered arms in opposite directions by
$$
 u=v+(1-v)(s\pm\mathrm i\varepsilon s(1-s)),\qquad 0<s<1 .
$$
Here $\varepsilon>0$ is fixed and each arm uses its own ordered parameters. Distinct points on one arm are separated by at least the difference of their real parts. On opposite arms
$$
 |s-s'+\mathrm i\varepsilon(s(1-s)+s'(1-s'))|
 \ge c_\varepsilon\min(s+s',2-s-s')
$$
for a positive constant, by the two endpoint estimates and compactness elsewhere. Thus every inverse collision distance is bounded by a constant times inverse powers of genuine adjacent gaps. An inverse distance to zero is bounded by $v^{-1}$, and distances to one are controlled by the outermost gaps. The positive powers from $a_k$ and all adjacent gaps therefore give boundary decay of any prescribed finite order when $\operatorname{Re}t$ is sufficiently negative.

For each ordered Miura coefficient the screening residue vanishes by [the adjacent product calculation](screening.md). The integrated current insertion is a sum of total derivatives in the individual screening positions, by the reversed-residue identity in [the three-sheet argument](channels.md#the-integrals). On the bent domain apply Stokes to the corresponding forms missing the differentiated variable. The bounds just proved kill all boundary terms, including the common endpoints of the arms. The remaining terms are precisely the module Ward identities. For the descendant values themselves one can straighten the paths by the same boundary decay, as there is no cross-arm pole. This treats the Ward primitives without assuming that the two arms may cross inside each primitive separately.

Here are explicit continuation coordinates. Use $v$ and $s_j=|D_j|/(1-v)$ on each arm. The $s_j$ on the left and those on the right separately sum to one. The Jacobian is $(1-v)^{n-1}$. Each $u_i$ is $v$ plus $(1-v)$ times the sum of the $s_j$ between $i$ and $k$, and each $1-u_i$ is $(1-v)$ times an outer sum. On each simplex use a smooth partition on which one coordinate stays bounded below and eliminate it. Near $v=0$ order all remaining small coordinates, including $v$, from largest to smallest. Substitute successive products $x_1,x_1x_2,\ldots$ for this ordered list. Each sum is a monomial times a smooth positive unit. A boundary power modulo integers is then
$$
 -t\left(\#\{\text{vanishing normalized gaps}\}
          +\sum_{\substack{i:\ u_i\text{ vanishes}\\\mathrm{screenings}}}a_i\right).
$$
There are at most $n-1$ vanishing normalized gaps, so the integer multiplying $-t$ is less than $N+M$. It is positive except for the face $v=0$ alone when $a_k=0$. At that exceptional face a polynomial moment is regular, with no negative powers. Away from $v=0$ order the simplex coordinates alone. The additional power at $v=1$ is $-Nt$ modulo integers. All indicated nonzero multiples have nontrivial monodromy by coprimality. Integrating the Taylor expansion in each product coordinate, with remainders of arbitrarily high order, proves meromorphic continuation and regularity at the required values. Integer shifts due to descendants preserve regularity on all allowed chambers. This also continues the Ward identities.

## The determinant before the current test

Take independent $A_i,B_j$ for the next computation. For an interval $1\le i\le j\le n$ put
$$
 X_{ij}=\sum_{\substack{i\le m\le j\\\mathrm{screenings}}}(1+A_m)
       +\sum_{\substack{i\le m<j\\\mathrm{internal\ gaps}}} B_m,
 \qquad H_{ij}=X_{ij}+B_{i-1}+B_j+2 .
$$
For columns $[D_0],\ldots,[D_{n-1}]$ in this order the determinant is
$$
 \boxed{\displaystyle
 \Delta=
 \Gamma\!\left(n+1+\sum_{\substack{0\le j\le n\\\mathrm{gaps}}} B_j\right)
 \prod_{\substack{0\le j\le n\\\mathrm{gaps}}}\Gamma(1+B_j)^{n-1}
 \prod_{\substack{1\le i\le j\le n\\\mathrm{intervals}}}
          \frac{\Gamma(X_{ij})}{\Gamma(H_{ij})}.}
$$

To prove it, begin with positive real exponents. Integrate the divergence of the vector with components $f u_iD_0D_j$ for $1\le i\le j$ and zero otherwise. The internal gap derivatives give $B_1+\cdots+B_{j-1}$. The end derivatives give
$$
 X_{1j}[D_0D_j]-(1+B_0)[u_1D_j]+(1+B_j)[u_jD_0]=0 .
$$
Since $u_1=1-D_0$ and $u_j=1+D_j+\cdots+D_n$, this is
$$
 H_{1j}[D_0D_j]+(1+B_j)
 \sum_{\substack{j<m\le n\\\mathrm{later\ gaps}}}[D_0D_m]
 =(1+B_0)[D_j]-(1+B_j)[D_0],\qquad 1\le j\le n .
$$
Replacing columns $0,\ldots,n-1$ with $1,\ldots,n$ gives sign $(-1)^n$ since the sum of all gaps is zero. The left matrix is triangular in the shifted columns, as $D_0$ is positive on every chamber. The right matrix on the unshifted columns is a scalar plus a rank-one matrix. Its determinant gives
$$
 \frac{\Delta(B_0+1)}{\Delta(B_0)}
 =
 \frac{(1+B_0)^{n-1}\left(n+1+\sum_{\substack{0\le j\le n\\\mathrm{gaps}}}B_j\right)}
 {\prod_{\substack{1\le j\le n\\\mathrm{initial\ intervals}}} H_{1j}} .
$$
This identity can equally be used after cross multiplication.

To fix the constant send $B_0$ to $B_0+L$ for integers $L\to\infty$. In chamber $k$ rescale only $u_i=y_i/L$ for $1\le i\le k$ and multiply the row by $L^{X_{1k}}$. The factor $(1-y_1/L)^{B_0+L}$ is bounded by $\exp(-y_1)$ and converges to it. Polynomial growth on $0<y_k<\cdots<y_1$ is integrable against this bound. The unscaled positions lie in the bounded simplex $0<u_{k+1}<\cdots<u_n<1$. For columns $1,\ldots,n$ the limit is triangular, since the gaps of index below $k$ in this list tend to zero. The diagonal gap tends to $-u_{k+1}$, including $-1$ at $k=n$.

Using Euler's beta function $\mathrm B$, the negative of the resulting diagonal entry is
$$
 \Gamma(X_{1k})
 \prod_{\substack{2\le i\le k\\\mathrm{left\ arm}}}
       \mathrm B(X_{ik},1+B_{i-1})
 \prod_{\substack{k<j\le n\\\mathrm{right\ arm}}}
       \mathrm B(X_{k+1,j}+B_k+1,1+B_j).
$$
Indeed the left ratios are $y_i/y_{i-1}$, leaving the gamma integral in $y_1$. The right ratios are $u_j/u_{j+1}$ with first endpoint power $B_k+1$ from the crossing gap and the moment. The diagonal signs cancel the earlier column sign. In the product over $k$ the beta denominators $\Gamma(X_{ij}+B_{i-1}+1)$ from the left cancel precisely the corresponding right numerators, for $i\ge2$. Each $\Gamma(1+B_j)$ with $1\le j\le n$ occurs $n-1$ times. This is the limit of the boxed product under the same rescaling, by
$$
 \lim_{L\to\infty} L^{y-x}\Gamma(L+x)/\Gamma(L+y)=1.
$$
The shift relation and nonzero common limit prove the formula for positive exponents. Meromorphic continuation gives the general identity.

At the physical powers an interval of length $l=j-i+1$ gives
$$
 X_{ij}=l-t(a_i+\cdots+a_j+l-1),\qquad
 H_{ij}=l+2-t(a_i+\cdots+a_j+l+1).
$$
In $X_{ij}$ the integer multiplying $t$ lies between zero and $M+N-2$. If zero then $X_{ij}=1$. In $H_{ij}$ it lies between two and $M+N$, with equality at the upper end only for the full interval on $a_0=0$, where $H_{1n}=1$. The remaining leading gamma argument is $N(1-t)>0$. Thus the complete moment determinant is finite and nonzero even on all walls.

## Testing with the Miura modes

The current of sheet $i$ in the transmitted top test has expansion
$$
 J_i(z)=p\mu^i z^{-1}+pD_{i-1}z^{-2}+\cdots .
$$
Indeed the insertions at one and at the screening positions contribute $p\theta-p\alpha_1-\cdots-p\alpha_n=0$ to the charge and $p(\theta-u_1\alpha_1-\cdots-u_n\alpha_n)$ to the next coefficient. The latter vector has exactly the displayed gap components.

Write $U_s$ for the coefficient of $(d\partial)^{N-s}$ in the [ordered Miura product](screening.md), and $U_{s,1}$ for its mode multiplying $z^{-s-1}$. Put $b_i=p\mu^i-d(N-i)$. For the auxiliary scalar variable $w$ define
$$
 P_i(w)=
 \prod_{\substack{j<i\\\mathrm{earlier\ sheets}}}(w+b_j-d)
 \prod_{\substack{j>i\\\mathrm{later\ sheets}}}(w+b_j) .
$$
Apply the differential operator to $z^m$. Reading $z^{m-N-1}$ gives
$$
 p\sum_{\substack{1\le i\le N\\\mathrm{sheets}}} D_{i-1}P_i(dm).
$$
An extra inverse power at sheet $i$ lowers by one the power acted on by every earlier derivative. This accounts for the shift by $-d$. Reading the same coefficient after putting derivatives to the right gives the transmitted $U_{s,1}$ tests in the monic basis $w(w-d)\cdots(w-(N-s-1)d)$ for $w=dm$. At $s=N$ the product is one. The degree-$N-1$ coefficient vanishes by the trace condition.

For rows of decreasing monomial degree and columns $P_1,\ldots,P_N$, evaluation at $w=-b_m$ gives a triangular matrix. Dividing by the evaluation Vandermonde cancels all factors $b_j-b_m$ with $j>m$. The remaining determinant is
$$
 \prod_{\substack{1\le j<m\le N\\\mathrm{sheet\ pairs}}}(b_j-b_m-d).
$$
By polynomiality this also holds at coincident $b_i$. Subtract $P_N$ from all preceding columns and expand in the first row. Thus for rows the ordered chambers and columns the transmitted tests $U_{2,1},\ldots,U_{N,1}$, the determinant is
$$
 \boxed{\displaystyle
 (-p)^{N-1}\Delta
 \prod_{\substack{1\le j<m\le N\\\mathrm{sheet\ pairs}}}
 \big(p(a_j+\cdots+a_{m-1})-d(m-j+1)\big).}
$$
A zero of a factor forces $N$ to divide $m-j+1$. Only $j=1,m=N$ is possible, and then exactly at $a_0=0$. The corresponding rank drop is one, since the determinant has a simple zero when the first-minus-last charge difference varies. A matrix of corank at least two has all its first determinant derivatives zero. This rank assertion applies to the polynomial test matrix before multiplication by the invertible moment matrix.

Keeping only the $r$ rows with $a_k>0$ therefore gives rank at least $r-[a_0=0]$. These tests use the universal Miura currents. They measure Ward functionals on the Verma inputs and the contragredient outgoing top extended to its Verma module. No Heisenberg current is needed as an external test.

## Every nonzero root step

Suppose $\nu=\mu+e_i-e_j$ with $i<j$ is integrable. The screening charge requires exactly the chains $1,\ldots,i-1$ and $j,\ldots,n$. Use the orders
$$
 1>u_1>\cdots>u_{i-1}>0,\qquad
 0<u_j<\cdots<u_n<1 .
$$
Omit an empty chain. The two chains are mutually orthogonal in the brane metric. The terminal labels $a_{i-1},a_j$ are positive whenever the corresponding chain exists, since the root step subtracts one from those labels. The same bent-arm proof works with zero as the fixed common lower endpoint. Use ratios $u_m/u_{m-1}$ on the left and $u_m/u_{m+1}$ on the right. The top value is
$$
 \prod_{\substack{1\le m<i\\\mathrm{left\ chain}}}
 \mathrm B(X_{m,i-1},1-t)
 \prod_{\substack{j\le m\le n\\\mathrm{right\ chain}}}
 \mathrm B(X_{j,m},1-t) .
$$
Each interval contains its positive terminal label and has length at most $N-2$. Hence neither its first beta argument nor its sum of arguments is integral. In particular the top is nonzero. For descendants the individual ratios near zero give the same interval powers. Near one the endpoint sums are resolved by ordering the small differences of the ratios from one. Their powers modulo integers are $-lt$ with $1\le l\le N-2$. These integrals therefore continue regularly.

For $i>j$ exchange zero and infinity in the positive-step block starting at $\nu^*$ and ending at $\mu^*$. The star reverses the Dynkin labels, so $\mu^*-\nu^*$ is positive. The middle label $\theta$ is self-dual. This construction uses a permutation of a three-point functional, with the corresponding contragredient charges.

Run `python3 -IB valleys.py | cmp - valleys.log` for rational checks of the determinant and the wall ranks.

Independent calculation by Codex `bulk_four`.
