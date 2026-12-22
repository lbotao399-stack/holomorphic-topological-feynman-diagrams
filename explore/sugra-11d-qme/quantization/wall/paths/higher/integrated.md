# The scalar integral at determinant ten

For the [orthogonal trace kernel](../README.md) $K$ in dimension sixteen, on integrated positive jets with $50+h$ derivatives at vector count $h$,
$$
                 H^{25}(K,d_g+d_X)=0 .
$$
Here $d_g$ splits gauge letters by the bracket and $d_X$ is vector transport. The result also holds through seven vector arguments. We compute the remaining scalar term using [translation on open paths](translation.md). No assumption about a physical solution of either earlier wall equation enters the calculation.

## The cost filtration after integration

Take $Q=25$ and spatial determinant exponent $N=10$ on the five first-jet directions $E$. Use the [endpoint reduction](translation.md#removing-one-column). Write $\ell\ge17$ for half the excess of even over odd endpoints after including the lowering variables $z$. If $k$ is their degree and $e$ counts path letters beyond the first on each path, the test is $e-k=Q-\ell$.

Remove the top product of the fifteen even-even singleton variables $X$, representing the omissions by exterior variables $\chi$. Let $m$ count these omissions. The remaining spatial exponent is $n=N-3=7$. Keep the skew doubleton $D$ and the three mixed traceless singleton columns. All other paths are marks. Write $r=1,0,-1$ for a mark with respectively two, one or zero even ends. A mark of length $j$ has cost $c=j-1-r>0$ and parity $c$ modulo two. Write $u$ for the sum of costs, $l$ for the number of marks and $T$ for their total length.

Let $d$ be the degree of $D$ **minus** $k$. Counting letters and endpoints gives
$$
 \begin{aligned}
 e-k&=d+T-l,&
 \ell&=15-m+d+\sum_{\text{marks}} r,\\
 m&=Q+15-2\ell-u,&
 d&=m+\ell-15-\sum_{\text{marks}} r .
 \end{aligned}
$$
There is no lower bound of zero on $d$ before adding $k$. A joining or a lowering raises $e-k$ by one and removes at most one $X$. Therefore cost never decreases. At fixed cost only operations using one $X$ enter. They preserve the individual costs and send a marked odd end to an even end, or act on the unmarked factors.

Keep the number of odd ends on marks as a second filtration, starting with the largest number. Put $H=(\operatorname{Sym}^2 U)^*$ for the dual of the three head-pair colours, restricted to the diagonal $\mathrm{SL}_2$. The omitted variables have type $E^*\otimes H$. The first differential $\partial_0$ preserves all marks. As in the [rectangular calculation](kostant.md#two-independent-copies-of-the-last-three-variables), with the trace column now eliminated, its coefficient space is precisely
$$
            \operatorname{Sym}^{B}\!\big(\Lambda^2(E\oplus H)\big),
     \qquad B=5n-T+m-d=5n+15-\ell-u-l .
$$
Indeed the three blocks of the skew tensor are $D$, the traceless columns and $z$, of degrees $d+k,5n-2d+m-T-2k,k$. On a single vector of $H$ the rectangular differential replaces it by a spatial vector and the corresponding omission. Extended to the three blocks this is exactly the joining with a mixed singleton and the lowering on $X$ with its commutator coefficient. The identification of the last block uses the alternating three-colour bracket. It is nonzero, and the relative constants of the two replacements can be absorbed in the two block identifications. Neither identification acts on a mark.

## The possible representations

Use [Kostant's theorem](kostant.md#the-finite-test) for the abelian algebra $\operatorname{Hom}(H,E)$. Only paired rows occur in the polynomial coefficient, with multiplicity one. Write these rows as
$$
           \lambda=(z_1,z_1,z_2,z_2,z_3,z_3,z_4,z_4),
             \qquad z_1+z_2+z_3+z_4=B .
$$
The $z_i$ here are partition entries. If the five spatial positions in the shuffle are $i_1<\cdots<i_5$ and the other three are $j_1<j_2<j_3$, use
$$
 \sum_{\substack{1\le t\le5\\\text{spatial rows}}}(i_t-t)=m,\qquad
 \alpha_t=\lambda_{i_t}+t-i_t,\qquad
 \beta_t=\lambda_{j_t}+5+t-j_t .
$$
Tensor the spatial exterior factors of the marks by the vertical Pieri rule. For a resulting shape $\mu$ we require $\alpha_t=n-\mu_{6-t}$. These five conditions determine at least three pairs in $\lambda$, and $B$ fixes the remaining pair. The odd-odd singleton $\Theta$ is a single odd copy of $E$, so $b$ of these contribute $\Lambda^b E$. For upper bounds the other marks may be treated as labelled.

Require the colour type of $\beta$ to pair with the marked colours. On $H$ use torus weights $1,-1,0$ in half-units of the diagonal generator. Branching to the first two coordinates gives all interlacings $\beta_1\ge i\ge\beta_2\ge j\ge\beta_3$, each contributing weights $i-j,i-j-2,\ldots,j-i$. Subtracting successive weight multiplicities gives the integral spins. A mixed mark has spins zero and one. An even-even mark has spin one for odd length and zero for even length. An odd-odd mark has the opposite assignment. Tensor these by the ordinary spin rule. This enumeration gives only the following systems. A string in the second column lists the costs, and a string in the third column lists the four paired lengths. The ordering of marks uses increasing cost and then length.

| $\ell$ | Costs | Paired lengths | $m$ | Mark lengths | Width | Kernel before joining marks | Joint rank |
|---:|---|---|---:|---|---:|---:|---:|
| 17 | 111 | 7776 | 3 | 111 | 190 | 1 | 190 |
| 17 | 12 | 7777 | 3 | 12 | 710 | 2 | 710 |
| 17 | 1111 | 7666 | 2 | 1112 | 3340 | 1 | 3340 |
| 17 | 112 | 7766 | 2 | 112 | 6310 | 1 | 6310 |
| 17 | 11111 | 6665 | 1 | 11112 | 200 | 1 | 200 |
| 17 | 1112 | 6666 | 1 | 1113 and 1122 | 1920 | 5 | 1920 |
| 17 | 111111 | 6555 | 0 | 111122 | 540 | 2 | 540 |
| 18 | 11 | 7777 | 2 | 11 | 30 | 1 | 30 |
| 18 | 1111 | 6666 | 0 | 1112 | 20 | 1 | 20 |

There is no scalar system at $\ell=17$ and cost zero, one or two. In particular the unmarked point calculation is unnecessary after integration.

## Joining the marked paths

In every row the coefficient representation is a determinant power times a single exterior power of $E\oplus H$. Remove the determinant of exponent $z_4$. The exterior degree left is $2(B-4z_4)$ and the spatial determinant exponent left is $n-z_4$. The colour determinant is trivial on $\mathrm{SL}_2$. The remaining operator on this exterior power is literally the replacement $H\to E$ with an omission. At fixed costs neither the unmarked differential nor joining $X$ with a mark mixes different $\lambda$.

For clarity, let the two even colour directions have labels $0,1$ and their odd duals have labels $2,3$. Use the symmetric monomials $00,01,11$ for the $X$ colours. The holes and the last three directions of the coefficient exterior power use the **same dual basis** of these three monomials. A mark is an ordered pair of end labels followed by a spatial exterior word of length $j$. Interchanging ends of parities $p_1,p_2$ has sign $(-1)^{j+1+p_1p_2}$. Interchanging marks of costs $c,c'$ has sign $(-1)^{cc'}$.

The differential $\partial_1$ decreasing the number of marked odd ends by one is the following sum.

1. Put each odd end of each mark first, including the exchange sign. For its dual basis label $\alpha$ in $\{0,1\}$ and each even label $\beta$ in that set, replace it by $\beta$.
2. Prepend the new spatial letter $i$ to the mark and multiply on the left by the omission in direction $i$ dual to the sorted colour pair $\alpha\beta$. The coefficient is $1+\delta_{\alpha\beta}$, where the delta tests equality of the two basis labels.
3. Put the new path and all marks in order with the preceding signs.

Indeed the even-even singleton has two symmetric orientations. Contracting with the specified odd end leaves the other even label. On equal labels both orientations contribute. Moving the singleton's letter past the marked ends contributes a sign determined by the endpoint type alone. With the odd derivative on $X$ represented by left multiplication on the holes, the remaining operation on a marked factor preserves its parity. Moving the derivative on that factor to its position and moving the output back therefore give the ordinary even action on the product. Any common sign or nonzero multiplicity at a fixed cost and source endpoint type is absorbed by rescaling the path spaces successively along the chain of zero, one and two even ends. This works simultaneously on every product, including repeated marks. The third step retains the relative signs of the two possible odd ends. The [integer checks](integrated.py) verify equivariance and square zero on every single mark. The action on different factors anticommutes by the exterior omissions.

## Exact rank test

Use the leading term $A$ of a cocycle at fixed cost and maximal remaining number of marked odd ends. Subtract a full boundary to make its $\partial_0$-closed coefficient harmonic for the rectangular differential. That is, require also $\partial_0^{\mathsf T} A=0$ in the ordered exterior basis of the holes and the reduced coefficient. This is allowed in each group type. Indeed the kernel of the two equations is invariant under the two compact unitary groups on $E,H$ and hence their complexifications. The decomposition commutes with the marks. In particular it respects the diagonal colour action even with the monomial basis used above.

The next equation requires $\partial_1 A$ to be a $\partial_0$-boundary. In the row with two possible mark distributions they have the same number of odd ends and must be tested together. It suffices to use just the target coordinates admitting **no** incoming $\partial_0$ monomial. In an output with omission $(i,\alpha)$, an incoming term using this omission needs spatial direction $i$ present and colour direction $\alpha$ absent from the coefficient exterior power. If every omission fails this condition, the coordinate of $\partial_1 A$ must vanish.

The [matrices](integrated.py) use the full zero-weight space with the required spatial determinant weights and the actual graded permutation signs on repeated marks. The rows impose the four simple spatial raisings, colour raising, $\partial_0$, its transpose and the indicated coordinates of $\partial_1$. At both $1009$ and $997$ the [receipt](integrated.log) gives
$$
       13260-13245=15,\qquad 13260-13260=0 .
$$
The first number of possible classes is a modular upper bound. The joint full column ranks prove injectivity in characteristic zero. Thus every leading coefficient is removable. Subtracting a full boundary can only change subsequent terms of the filtration. Iteration through the costs and the endpoint sequences proves vanishing of the no-cycle scalar integral.

## Return to the trace kernel

The [two-copy argument](cycles.md#the-degree-twenty-five-tests) removes all positive-cycle terms of the scalar and one-vector integrals and all two-vector obstructions. The [one-vector calculation](coupled.md) and the [higher-vector tests](../README.md#determinant-order-ten) remove the remaining entries, with all outgoing tests through vector degree seven. This proves the claimed vanishing. The [joint insertion](../../ten.md#what-the-next-wall-equation-must-control) still has to be lifted and projected in order to use it on the actual wall equation.

Run the independent integer and modular calculations with
~~~sh
python3 -IB integrated.py | cmp - integrated.log
~~~
