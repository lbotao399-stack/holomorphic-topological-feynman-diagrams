# A torsion line at every distinct resonance

The [uniform cutoff](cyclic-cutoff.md) is sharp. At every distinct primitive spectrum $(N-l,-N,l)$, $N\ge3$, the first possible index
$$
                            R=2N-2
$$
has a direct summand of length one in exterior degree three of the ordinary normal complex $\ker H$. We give a three-term two-cochain whose product with a single ghost gives the cocycle, a primitive after multiplication by the spectral parameter, and a cycle on which its value is $(N-1)(N+2)$. Its products with the known plane classes give independent examples on the full open of invertible pencils. This calculation does not imply that a globally supported class hits any example.

## The cochain

Use the [lift of cyclic Hamiltonians](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) and write
$$
 A_i=P^{N+i}Q^i,\quad B_i=P^iQ^{N+i},\quad
 D_i=P^iQ^{2N+i},\quad H_j=(PQ)^{j+1}
                     \qquad (i\ge0,\ j\ge1).
$$
For a mode $U$ let $c_U,\xi_U$ denote its odd vector and even form coefficients, respectively. The bracket coefficient of $P^iQ^j$ against $P^aQ^b$ is $ib-ja$ and the result has exponents $(i+a-1,j+b-1)$. Use the alternating two-cochain $\sigma$ with the only nonzero entries up to reversal
$$
 \sigma(B_0,H_N)=1,\qquad
 \sigma(D_0,A_1)=N+2,\qquad
 \sigma(A_0,D_1)=-(N+2)/2 .
$$
Its differential is zero. Indeed $A_0,B_0$ are never bracket outputs. Producing $H_N$ requires $A_i,B_{2-i}$ since a higher charge costs too much. The term with $i=2$ repeats $B_0$ in the triple. Producing $D_0,D_1$ requires respectively $B_0,B_1$ and either $B_0,B_2$ or $H_1,D_0$. Producing $A_1$ requires $H_1,A_0$. The three cyclic sums of $\sigma([X,Y],Z)$ are
$$
\begin{array}{c|r}
 (A_0,B_0,B_2)&-2N(N+2)/2+N(N+2)=0\\
 (A_1,B_0,B_1)&-N(N+2)+N(N+2)=0\\
 (A_0,H_1,D_0)&-2N(N+2)+4N(N+2)/2=0 .
\end{array}
$$
The statements on bracket outputs follow also by equating the two exponents with all input degrees at least three. No linear Hamiltonians are included.

Set
$$
 \gamma=\sigma\wedge c_{A_0},\qquad
 \epsilon=N\lambda_1+(N-l)\lambda_2 .
$$
Here $\lambda_i$ are the varying ordered eigenvalues. On the normalized curve $\epsilon$ is a local parameter, since its zero line is transverse to the unit-determinant curve. The charge of $\sigma$ is opposite that of $c_{A_0}$. Every term of $\gamma$ has total normal weight $4N-4$ and $H\gamma=0$. In the [ordinary normal differential](resonances.md#positive-weights-and-the-plane-constant),
$$
    d\gamma=0,\qquad
    d(\sigma\,\xi_{A_0})=\epsilon\gamma,\qquad
    d\left(\frac{H\delta}{2R}(\sigma\,\xi_{A_0})\right)=\epsilon\gamma .
$$
In fact $dc_{A_0}=0$, $d\xi_{A_0}=\epsilon c_{A_0}$ and the last projector commutes with the differential in charge zero. The expression in parentheses in the last equation belongs to $\ker H$.

## The semisimple test

Take the pure exterior three-chain
$$
\begin{aligned}
 W_p={}& A_p\wedge B_0\wedge H_{N-p}
       -\frac{N-p+1}{2}\sum_{t=0}^{N-p-1}
                 A_{p+t}\wedge B_{N-p-1-t}\wedge H_1,\\
 C_N^{\rm cyc}={}&(N-1)(N+2)W_0-2(N^2+2)W_1+N(N-1)W_2 .
\end{aligned}
$$
Here $p=0,1,2$ and the sum runs over all splits of the shift $N-p-1$. Use the common boundary sign of the [charge computation](cyclic-cutoff.md#one-pair). The terms bracketing $H_1$ into a charged mode telescope. With $j=N-p$ the remaining terms are
$$
 \frac{\partial W_p}{N}=(N+p)H_{N-2+p}\wedge H_{N-p}
                 -\frac{j(j+1)}2(2N-1) H_{2N-3}\wedge H_1 .
$$
In the first term $p=1$ gives zero and the other two terms cancel with the indicated coefficients. For the second term the identity is
$$
 (N-1)(N+2)N(N+1)-2(N^2+2)(N-1)N
                           +N(N-1)(N-2)(N-1)=0.
$$
Thus $\partial C_N^{\rm cyc}=0$, also when $N=3$ and $W_2=0$. Only the first term of $W_0$ contributes to the pairing,
$$
                \gamma(C_N^{\rm cyc})=(N-1)(N+2),\qquad
                (H\delta\gamma)(C_N^{\rm cyc})=2R(N-1)(N+2).              \tag{1}
$$
At $N=3$ this is a different integral representative from [the tabulated order-seven cycle](two-cycles.md). The Hamiltonian lift and physical normalization are unchanged.

At $\epsilon=0$ the differential preserves even count, so the pure exterior boundary test proves that the reduction of $\gamma$ is nonzero. Its class cannot be divisible by $\epsilon$ over the local ring. Since it is annihilated by $\epsilon$, the elementary divisor decomposition over this discrete valuation ring gives a length-one direct summand. This does not bound the other summands.

## Products on the open

Consider the ordinary degree $T+12$, principal weight $5T$, $T=2k-3$. Use a relative plane cocycle $\beta$ of weight $w$ and degree $n$ in one of the [known one-dimensional groups](../planar-chains.md), including the [weights fourteen and twenty-two](../../further-twist/coherence/translations/area.md). With the test above the nonlinear exterior count before $H$ is two. By the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) a product with frame degree $a$ requires
$$
                      w=4(k-N)-2,\qquad n=4N-a .
$$
Use only $R\le k-2$, the range for the global image. The table counts independent examples on the open in this range, one for each frame monomial and unordered spectrum in the row. It gives lower bounds on the open cohomology.

| $k$ | $N$ | $R$ | $(w,n)$ | Frame degrees in the monomial | Number |
|---:|---:|---:|---:|---|---:|
| 7 | 3 | 4 | $(14,9)$ | 3 | 1 |
| 8 | 4 | 6 | $(14,9)$ | 7 | 1 |
| 9 | 3 | 4 | $(22,9)$ | 3 | 1 |
| 10 | 4 | 6 | $(22,9)$ | 7 | 1 |
| 11 | 3 | 4 | $(30,12)$ | none | 1 |
| 12 | 6 | 10 | $(22,9)$ | 3, 5, 7 | 1 |
| 13 | 5 | 8 | $(30,12)$ | 3, 5 | 2 |
| 14 | 6 | 10 | $(30,12)$ | 3, 9 or 5, 7 | 2 |
| 15 | 7 | 12 | $(30,12)$ | 7, 9 | 3 |

To construct the classes use the [block transgressions](planar-low.md#a-supported-test-with-the-full-planar-algebra) as in [the eleventh-order products](eleven-pencil.md#gluing-and-independent-classes). After taking the three normal residues, let $b$ be the plane constant and $p_2$ the plane curvature polynomial. Take the product of the indicated transgressions and $\beta\gamma/b$ in the negative Laurent row. If the factor $\eta_3$ occurs, replace $\eta_3\beta$ by $\eta_3\beta-\rho$ before multiplying by the other factors, where $d\rho=p_2\beta$. This is possible since the relative plane group in degree $n+4$ vanishes. The product is closed because every remaining differential term contains a factor $b$ before division by $b$.

Forget $b$ support and set $b=0$. The corresponding pure frame coefficient is $\beta\,\delta\gamma$ up to the connecting sign. The transgressions can be taken with curvature corrections in $b^2$ and higher powers, and a contraction on a frame factor lowers its degree. In degree $n-4$ the relative plane group vanishes, so $\beta$ remains nonzero in the absolute calculation. Equation (1) detects this coefficient on the semisimple spectrum. On the generic overlap the coefficient vanishes since $\epsilon$ is a unit there. Equivalently after forgetting support and reducing, all normal coefficients of the representative are multiples of $\gamma$ or $\delta\gamma$, both exact there. The [injection at positive index](generic.md#forgetting-the-plane-support-in-positive-index) proves vanishing on the overlap. This gives extension with zero on the complement by the two-open sequence, as in [the exceptional cycles](two-cycles.md#passage-to-the-supported-jet-complex).

The finite translates under the ordering and cube-root choices give a descending class. The spectrum is real up to scale and distinct, so it has no nonidentity permutation combined with a cube-root rescaling fixing its ordered point. Distinct $l$ give distinct spectra up to permutation when $0<2l<N$ and $\gcd(l,N)=1$. On one chosen branch each class has the nonzero pairing (1), and other spectral points and frame monomials are distinguished by restriction and the frame projection. This proves independence on the open. At $k=8$, for example, the [global comparison](eight-pencil.md) kills the entire image there despite the open class.

Run `python3 -IB cyclic-line.py | cmp - cyclic-line.log` for the [replay](cyclic-line.log). It checks every split entering $d\sigma$, the chain boundary and the pairing for $3\le N\le40$, and enumerates the displayed products. The identities above apply at all $N\ge3$.
