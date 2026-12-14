# A marked chain with two fixed sides

Choose one side $BC$ for the first $p$ stars, with $U$ the final
vertex of this prefix. In $BUC$ insert $n$ stars in succession
along the new side $UC$ and mark the last vertex. Take $p\ge1$,
$n\ge2$ and $h=p+n$. Write $I_{p,n}$ for the positive single-disk
mass. Its sign in the [static formula](static.md) is
$(-1)^{h(h+1)/2}$. The first side and the direction of the turn
give six copies at every $(p,n)$.

We give an exact positive sum and finite rational enclosures for
these integrals. This treats arbitrary lengths on **both** sides
of the turn. For $n=2$ the [shorter evaluation](turn_marked.md)
gives a closed form. For even $h$ each summand below is rational
for $n$ even, rational divided by $\pi$ for $n$ odd.

## Independent beta coordinates for an ordered chain

Use the [ordered slopes](fixed_marked.md#ordered-slopes-in-the-triangle)
on the suffix, reindexed by $i=1,\ldots,n$. The position has
barycentric coordinates $(A_i,A_i y_i,A_i z_i)$ in $BUC$,
$A_0=1$, $y_0=z_0=0$. The slope lists
$D_i=(y_i-y_{i-1})/r_i$ and $E_i=(z_i-z_{i-1})/r_i$ are
strictly decreasing with $D_{n+1}=E_{n+1}=0$.
The measure before normalization is
$$
 \prod_{i=1}^n \pi^{-1/2} A_i^3 r_i^{3/2}e^{-r_i}
                          \,dr_i\,dD_i\,dE_i.
$$

Set $R=\sum_i r_i$, $u_i=\sum_{j\le i} r_j/R$,
$x=A_n$, and write $d_i=D_i-D_{i+1}$, $e_i=E_i-E_{i+1}$.
Use the shares and cumulative shares
$$
 v_i=xRu_i(d_i+e_i),\quad b_i=d_i/(d_i+e_i),\qquad
 V_i=x+\sum_{j\le i}v_j .
$$
Here $V_0=x$, $u_n=V_n=1$ since $A_n^{-1}=1+y_n+z_n$.
The new independent variables, besides $R,b_i$, are
$$
 P_i=\frac{V_{i-1}}{V_i},\qquad
 T_i=V_i\left(\frac1{u_i}-\frac1{u_{i+1}}\right),\qquad
 Z'_i=\frac{1+\sum_{j>i}T_j}{1+\sum_{j\ge i}T_j}.
$$
Use $T_i,Z'_i$ only for $i<n$, with $T_i$ auxiliary to $Z'_i$.
In particular $P_i,Z'_i,b_i$ range freely over $(0,1)$.
The inverse first restores $V_i,T_i,u_i$ backwards, then
$r_i,d_i,e_i$ and the two slope lists.

**Product law.** After normalization, $R$ has gamma shape $n/2$
and rate one, each $b_i$ is uniform, and the remaining variables
have the following beta parameters, all independently.
$$
 P_i:\ (n-(i-1)/2,2), \qquad
 Z'_i:\ (i/2,5/2).
 \tag{1}
$$

Indeed $L_i=x/A_i=x+\sum_jv_j\min(u_i,u_j)/u_j$ obeys
$L_i/u_i=1+\sum_{j\ge i}T_j$ by telescoping.
The Jacobian from slope differences to shares, in the density,
is $x^{-2n-1}\prod_i v_i/(Ru_i)^2$. This uses
$\prod_i(d_i+e_i)$ for the splits, and
$x^{-n-1}/\prod_i(Ru_i)$ for the change in their sums.
Extract $\pi^{-n/2}R^{n/2-1} e^{-R}\,dR$ and the uniform splits.
The remainder, with $u_0=0$, is
$$
 x^{n-1}\prod_i v_i\,dv_i
 \prod_i (u_i-u_{i-1})^{3/2}u_i^{-2}L_i^{-3}
 \prod_{i<n}du_i .
$$
The reciprocal differences have inverse Jacobian
$\prod_{i<n}u_i^2$. For $i>1$ use
$u_i-u_{i-1}=u_i u_{i-1}T_{i-1}/V_{i-1}$.
All powers of $u_i$ cancel. This leaves
$$
 x^{n-1}\prod_i v_i\,dv_i
 \prod_{i<n}\frac{V_i^{-5/2} T_i^{3/2}\,dT_i}
                    {(1+\sum_{j\ge i}T_j)^3}.
$$
Substitute $V_{i-1}=P_i V_i$ in the simplex. The factors from
$v_i$ and the Jacobian together are $\prod_i V_i^2(1-P_i)$.
Finally $T_i=(1/Z'_i-1)\prod_{j>i}(Z'_j)^{-1}$
gives $(Z'_i)^{i/2-1}(1-Z'_i)^{3/2}$. This proves (1).
The unreduced mass is therefore
$$
 \frac{\Gamma(n/2)}{\pi^{n/2}}
 \prod_{i=1}^n {\rm B}(n-(i-1)/2,2)
 \prod_{i=1}^{n-1} {\rm B}(i/2,5/2)
 = J_n(0)=\frac{2\cdot12^n}{(2n)!(2n+2)!},
$$
where the equality follows also by taking the ratio at successive
$n$ or by [the fixed-side formula](fixed_marked.md).

## Effective resistance at the turn

Use $K=2(G_B+G_C)/s^2$ of the
[attachment identity](turn_marked.md#attaching-an-arbitrary-continuation).
Here $s=x y_n$ is the mark share towards $U$ and
$G_B,G_C$ are the increments to the $UB,UC$ conductances.
At the first star the $B,U$ shares are $A_1,A_1r_1D_1$,
so $2G_B=x^2 D_1$ by its scale $x^2/(2A_1^2r_1)$.
All stars add to $UC$ with $U,C$ shares $A_i r_i D_i,A_i r_i E_i$.
Earlier effective stars already include increments on the replaced
spokes. Hence
$$
              K=\frac{D_1+\sum_i r_iD_iE_i}{y_n^2}.
$$

Introduce recursively
$$
\begin{aligned}
 W_0&=0,& W_i&=P_iW_{i-1}+(1-P_i)b_i,\\
 Z_1&=1,& Z_{i+1}&=Z_i Z'_i,\\
 H_1&=0,& H_{i+1}&=P_{i+1}\{H_i+Z_i(1-Z'_i) W_i(1-W_i)\}.
\end{aligned}
$$
Then $V_i W_i=\sum_{j\le i} b_j v_j$, in particular $W_n=s$.
The denominator $D=Z_n W_n+H_n$ gives
$$
 \rho=\frac1{1+RK}=\frac{Z_n W_n^2}{D},\qquad
                 Z_nW_n\le D\le W_n,\quad Z_nW_n\le\rho\le W_n.
 \tag{2}
$$

To check the identity, expand $x^2 R(D_1+\sum_i r_i D_i E_i)$.
The linear part is $x\sum_i b_i v_i/u_i$ and the quadratic
part is $\sum_{i,j}b_i v_i (1-b_j)v_j/u_{\max(i,j)}$.
Inserting $1/u_i=1+\sum_{l\ge i}T_l/V_l$ gives
$$
 W_n(1-W_n)+\sum_{i<n} T_i V_i W_i(1-W_i).
$$
Add $W_n^2$ and multiply by $Z_n$. Now $Z_n T_i=Z_i(1-Z'_i)$,
giving $D$. It is a convex combination of $W_n$ and
$V_i W_i(1-W_i)$, each at most $W_n$. This also proves the bounds.

## Positive series

Write $a=p/2$, $c=n/2$, $b=n+(p+3)/2$. With $J_p(n)$ the
[terminal moment](fixed_marked.md#bare-and-terminal-values),
the positive mass satisfies
$$
 \frac{I_{p,n}}{J_p(n)J_n(0)}
   =\sum_{j\ge0}w_j\,\mathbb E \rho^{a+j},\qquad
 w_0=\frac{{\rm B}(a,b+1)}{{\rm B}(a,c)},\qquad
 \frac{w_{j+1}}{w_j}=\frac{(a+j)(a+c+5/2+j)}
                         {(2a+2c+5/2+j)(j+1)} .
 \tag{3}
$$
Indeed, in the conditional expectation
$\mathbb E_{\eta}(1-K\eta)_+^b$ of the attachment identity,
$\eta$ is independent gamma of shape $a$ and rate one.
Then $q=\eta/(\eta+R)$ has beta parameters $(a,c)$ independently
of $\rho$. The positive part requires $q<\rho$. Put $q=\rho t$.
The integral becomes
$$
 \frac{\rho^a}{{\rm B}(a,c)}
 \int_0^1 t^{a-1}(1-t)^b(1-\rho t)^{-(a+c+5/2)}\,dt.
$$
Binomial expansion proves (3), with $\sum_j w_j=1$ by
putting $\rho=1$. For $m=a+j$ expand again to obtain
$$
 \mathbb E\rho^m=
 \sum_{\ell\ge0}\frac{(m)_\ell}{\ell!}\,
      \mathbb E\left[Z_n^m W_n^{2m}(1-D)^\ell\right] .
 \tag{4}
$$
Here $(m)_\ell=m(m+1)\cdots(m+\ell-1)$, with empty product one.
Every term is positive, so the expansions commute with integration.
The bounds in (2) give convergence. For a direct remainder bound
after $\ell<L$, put $k=\lceil m\rceil$ and bound the conditional
relative tail of $(1-(1-D))^{-m}$ by
$$
     (1-D)^L \sum_{i=0}^{k-1}\binom{L+i-1}{i}D^i.
$$
In fact the normalized coefficients are probabilities, and
multiplying the generating series by that for $k-m$ convolves
with a nonnegative integer variable. The displayed expression is
the integer-shape tail by expansion, or by counting fewer than $k$
successes before the $L$th failure in Bernoulli trials of success
probability $D$. Multiply by $W_n^{\lfloor m\rfloor}$ and average
for an absolute upper bound tending to zero. Omitted $j$ terms
in (3) are bounded by their weight sum times the last retained
moment.

All the averages needed in (4) are finite beta products by (1).
For even $h$ and odd $n$ the half-integral shift $m$ on
$Z_n^m$ yields factors $1/\pi$ and $\pi$ at odd and even $i$
respectively in the moments of $Z'_i$. They pair exactly,
leaving just $1/\pi$ in $w_j$. For even $h,n$ all shifts in
(4) are integral and $w_j$ is rational.

## Rational enclosures by interpolation

For a shorter finite computation choose any distinct rational
squares $t_i$ in $(0,1)$, $1\le i\le N$. At these nodes let
$P$ match the values and derivatives of $x^{-m}$ with degree
less than $2N$. Put
$$
 Q(x)=\prod_i(1-x/t_i)^2,\qquad
 R_k(x)=Q(x)\sum_{\ell<k} x^\ell [z^\ell]\frac1{Q(z)} .
$$
All coefficients are rational. For every $x>0$,
$$
                  0\le 1-x^m P(x)\le R_k(x).
 \tag{5}
$$
To prove this first interpolate $(x+s)^{-k}$ for $s\ge0$,
writing $H_\ell(s)=[z^\ell](1/Q(z-s))$, where the coefficient
is taken in the reciprocal. Its relative error is exactly
$Q(x)\sum_{\ell<k}H_\ell(s)(x+s)^\ell$. Indeed subtract this
from one and divide by $(x+s)^k$. The result is polynomial,
has degree less than $2N$ and matches both data at every node.
Each $H_\ell$ is nonnegative and
$H_\ell'=-(\ell+1)H_{\ell+1}$, so the derivative of the
relative error in $s$ is
$-k Q(x)H_k(s)(x+s)^{k-1}\le0$. This proves (5) for $m=k$.
For $0<m<k$ use the positive representation
$$
 x^{-m}=\frac1{{\rm B}(m,k-m)}
       \int_0^\infty s^{k-m-1}(x+s)^{-k}\,ds.
$$
The value and first derivative integrals at the nodes converge
absolutely, so linear interpolation in the data gives (5).

Consequently, with $m=a+j$ and $k=\lceil m\rceil$, use
$$
 \mathbb E[Z_n^mW_n^{2m}P(D)]
 \ \le\ \mathbb E\rho^m\ \le\
 \mathbb E[Z_n^mW_n^{2m}P(D)]
   +\mathbb E[W_n^{\lfloor m\rfloor}R_k(D)] .
 \tag{6}
$$
Intersect this with the direct bounds from (2).
For node selection the [script](side_change.py) uses the monic
orthogonal polynomial of degree $N$ for the law of $D$ weighted
by $W_n^{\lfloor m\rfloor} D^k$. It solves the linear equations
on the first $2N$ moments and brackets the positive roots by a
rational grid of squares. Distinctness suffices for the proof.
Both matching conditions and the bounds are checked in rational
arithmetic.

For clarity, the expectation recursion uses
$F_i(r,b,m)=\mathbb E[W_i^r H_i^b Z_i^m]$. At $i=1$ it is zero
for $b>0$ and $\mathbb E(1-P_1)^r/(r+1)$ otherwise.
For $i>1$ use $A=n-(i-1)/2$ in this calculation only and set
$$
 L_i(r,b,m)=\mathbb E\left[
 W_{i-1}^{r}
 \{H_{i-1}+Z_{i-1}(1-Z'_{i-1})W_{i-1}(1-W_{i-1})\}^b
 Z_i^m\right].
$$
Binomial expansion uses only $F_{i-1}$ and the independent
$Z'_{i-1}$. Integrating the uniform split and $P_i$ gives
$$
 F_i(r,b,m)
 =\frac{A(A+1)L_i(r,b,m)}{(A+b+r)(A+b+r+1)}
 +\frac{r F_i(r-1,b,m)}{A+b+r+1}.
$$
The second term is absent at $r=0$. Indeed the coefficient
of $L_i(l,b,m)$ is
$r!(A)_{b+l}/[l!(A+2)_{b+r}]$ for $0\le l\le r$.
Finally expand $D^b=(Z_nW_n+H_n)^b$.

## Joint face powers

Any monomial in the $2h+1$ final face areas with nonnegative
integer powers also admits a positive double series. Write
$\ell$ for the total power on the suffix. In
[the shifted prefix calculation](turn_joint.md#shifted-prefix-moments)
put $d_p=n+\ell$ in place of $2+\ell$. Its proof through
(2) applies unchanged because all $n$ positions and all
$\ell$ area powers contribute one factor each of the prefix
terminal area, and the continuation enters the slope restrictions
only through $K_B,K_C$. In particular each summand of (1)
there comes with shift counts $e_B,e_C$, $e=e_B+e_C$,
and an exponent $\kappa\ge a+3/2+n+\ell$.
These symbols refer to that calculation, independently of the
slope differences above.

Let $F$ be the suffix area monomial in $BUC$ of area one and set
$$
 N_B=Z_n W_n^2 R K_B,\qquad N_C=Z_n W_n^2 R K_C.
$$
The factor following each prefix coefficient in (1) there equals
$$
 J_n(0)\frac{\Gamma(a+c)}{\Gamma(a+e)\Gamma(c)}
 \sum_{j\ge0}
 \frac{(\kappa+e+1-c)_j}{j!}\,
 {\rm B}(a+e+j,\kappa+1)
 \,\mathbb E\left[
 \frac{F N_B^{e_B}N_C^{e_C} Z_n^{a+j}W_n^{2a+2j}}
 {D^{a+e+j}}\right].
 \tag{7}
$$
Indeed $\eta$ now has gamma shape $a+e$. Use $q=\eta/(\eta+R)$
as before. The factor $R^{-e}$ gives density
$q^{a+e-1}(1-q)^{c-e-1}$ times the gamma prefactor after
integrating $\eta+R$. The cutoff $q<\rho$ permits $c-e\le0$.
Insert $q=\rho t$ and expand to get (7).
All expressions are nonnegative, and finite by the original
bounded area integral. The same parity statement as for (3)
holds since the nonintegral arguments of prefix beta ratios
are shifted only by integers.

To see that (7) again uses finite beta products at each pair of
indices, expand $D^{-a-e-j}$ as in (4).
The formulas proving (2) give
$$
 N_B=x\sum_i b_i v_i Z_n/u_i,\qquad
 N_C=\sum_{i,j} b_i v_i(1-b_j)v_j Z_n/u_{\max(i,j)}.
$$
Put $S_i=1+\sum_{l\ge i}T_l=Z_i/Z_n$.
All products $v_j/(u_j S_i)$ with $j\ge i$ are polynomials
in the independent shares and their complements, since
$$
 \frac{v_j}{u_j S_i}
 =v_j\prod_{l=i}^{n-1}Z'_l+
 \sum_{k=j}^{n-1}\frac{v_j}{V_k}(1-Z'_k)
                     \prod_{l=i}^{k-1}Z'_l,\qquad
 \frac{v_j}{V_k}=(1-P_j)\prod_{l=j+1}^k P_l .
$$
Taking $i=1$ handles $N_B,N_C$ using the factor indexed by
the larger index in $N_C$. The suffix areas are $x$ and the
pairs $A_{i-1}A_i(\Delta y_i,\Delta z_i)$. With $Z'_0=0$
these pairs are
$$
 \frac{x}{V_{i-1}}(1-Z'_{i-1})
 \sum_{j=i}^n \frac{v_j}{u_j S_i}(b_j,1-b_j).
$$
Indeed this follows from $A_i=x/(u_iS_i)$ and the formula for
$u_i-u_{i-1}$, also directly at $i=1$. The prefactor uses
$x/V_{i-1}=\prod_{l<i}P_l$. Thus $F$ is polynomial as required.

For a computable remainder note that $N_B+N_C=D(1-\rho)$,
so the expectation in (7) is at most
$\mathbb E[\rho^{a+j}(1-\rho)^e]$. This gives the same
inner tail bound as before, with $k=\lceil a+e+j\rceil$
and majorant $W_n^{\lfloor a+j\rfloor}$ in place of the full
conditional value. At $e=0$ the outer weights including the
gamma prefactor again sum to one. At $e>0$ divide the outer
coefficient by $(e)_j/j!$. The ratio of successive quotients is
$$
 \frac{(\kappa+e+1-c+j)(a+e+j)}
 {(e+j)(a+e+\kappa+1+j)} .
$$
Denominator minus numerator is affine with slope $c>0$.
Hence the quotients eventually decrease to zero by divergence
of the harmonic series. Beyond that point the first omitted
quotient bounds the entire remaining sum since
$\sum_{j\ge0}(e)_j\rho^j(1-\rho)^e/j!=1$.

## Sixth order

The [receipt](side_change.json) uses $J=7$ retained outer
weights and $N=12$ interpolation nodes per moment. It checks
the beta normalization through size 64 and the transfer identity
at rational interior controls. The following intervals are for
$10^{20}I_{p,n}$, rounded outwards. At $n=2$ the independent
enclosure $(113364300,256336043)$ contains the closed value
used in the table. The script bounds $\pi$ by alternating
series for $4(\arctan(1/2)+\arctan(1/3))$.

| Prefix | Suffix | Lower | Upper |
|---:|---:|---:|---:|
| 4 | 2 | 129126135 | 129126136 |
| 3 | 3 | 236549766 | 632352617 |
| 2 | 4 | 178437692 | 299832197 |
| 1 | 5 | 66423700 | 91678044 |

Combining six copies of each with the three fixed-side disks
bounds the signed contribution of these 27 disks to $D_6(1)$
between $-6960837523/10^{20}$ and $-3706127335/10^{20}$.
This includes the nine previously evaluated disks. It leaves
216 of the 243 successive one-vertex chains outside the bound.
The [full chain recursion](chain_state.md) supplies the other 216
contributions with rigorous bounds and arbitrary joint face powers.

~~~sh
python3 -B side_change.py | cmp - side_change.json
~~~
