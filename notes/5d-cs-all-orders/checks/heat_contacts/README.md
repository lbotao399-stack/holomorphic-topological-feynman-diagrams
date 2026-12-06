# The tree bracket and the two marked theta integrals

In the orientation of the [paper](../../paper.pdf), the bare position integrals on the two thetas are respectively

$$
\frac{[p_0p_1][p_2p_3]}{1280\pi^4},
\qquad
-\frac{[p_0p_1][p_2p_3]}{1920\pi^4}.
$$

Here $[pq]=p_1q_2-p_2q_1$ in the two holomorphic coordinates. The four external momenta in the paper label bivalent vertices $1,2,3,4$ in the program. The source at trivalent vertex $0$ can also vary, with vertex $5$ absorbing the negative sum. The signed color words and graph automorphisms are inserted after this position integration.

## Position integral

Let $T_A,T_B,T_C$ be the total times on the three oriented paths and $x_e=t_e/T_c$ the fraction of the path $c$ occupied by edge $e$. The Kirchhoff polynomial is $U(t)=T_AT_B+T_BT_C+T_CT_A$. With $B$ the incidence matrix grounded at vertex $5$, set $\Lambda=B^{\mathsf T}\operatorname{diag}(1/t_e)B$. The holomorphic Gaussian gives a mean $4y_e^i$ for $\bar z_e^i/t_e$, where $y^i=\operatorname{diag}(1/t_e)B\Lambda^{-1}p^i$ is the current in source coordinate $i$. It has zero covariance between two antiholomorphic components. For edges $e,f$ in paths $c,d$, direct conditioning of the real increments on their common end-to-end displacement gives

$$
2\left\langle\frac{\tau_e}{2t_e}\frac{\tau_f}{2t_f}\right\rangle
=\frac{\delta_{ef}}{t_e}-\frac{\delta_{cd}}{T_c}
+\frac{1}{T_c T_d(1/T_A+1/T_B+1/T_C)}.
$$

The deltas compare edge or path labels. Conditional on the endpoint, one path has normalized increment covariance $\delta_{ef}/t_e-1/T_c$. The common endpoint adds the last term to every pair of paths. On a path the current increases by the vertex source at each subdivision. Its time-weighted voltage sum is the same on all three paths. These equations with the prescribed endpoint divergence give the polynomial currents used in [position.py](position.py).

Use the projective section $1/T_A+1/T_B+1/T_C=1$. The three conductances then sum to one. For heat edge $j$ all three of its differentials are present. Each of the six other edges omits one differential and contributes its interior-product sign. Five differentials of each type must survive. Their wedge in the five relative vertex coordinates is the determinant of the corresponding five rows of $B$. Sorting the three blocks from coordinate to vertex order has sign $(-1)^{3\binom52}=1$. Multiplying the three minors, the edge permutation sign, the real covariance and the four holomorphic means gives the spatial coefficient. After removing the factor $4^4/2$, its polynomial on each mark is

$$
\begin{cases}
 \phantom{-}t_j[p_0p_1][p_2p_3]/U(t),&(1,3,3),\\
 -t_j[p_0p_1][p_2p_3]/U(t),&(2,2,3).
\end{cases}
$$

The seven differences on each graph vanish identically over the integer polynomial ring in two conductance coordinates, four independent segment fractions and ten source coordinates. Homogeneity extends the result to all positive times. Integration over the five relative vertices supplies the remaining $U(t)^{-5/2}/[4^2(4\pi)^5]$.

On the face $t_j=\varepsilon$, the six other times range from $\varepsilon$ to $L$. In units of the minimum time these intervals increase to $[1,\infty)$ as $\varepsilon/L\to0$. The faces partition the positive projective domain up to measure-zero ties. To integrate, put $R=(1/T_A+1/T_B+1/T_C)^{-1}$ and $w_c=R/T_c$. Then $U(t)=R^2/(w_Aw_Bw_C)$. For path lengths $n_A,n_B,n_C$ the ordinary measure contributes $\prod_c T_c^{n_c-1}$ and the Jacobian for the three path totals is $R^2/(w_Aw_Bw_C)^2$. Removing $dR/R$ leaves the simplex density $\prod_c w_c^{5/2-n_c}$ and the three segment-simplex volumes $1/(n_c-1)!$. Thus the positive projective integral is absolutely convergent and equals

$$
\frac{1}{\Gamma(7/2)}
\prod_{c\in\{A,B,C\}}\frac{\Gamma(7/2-n_c)}{(n_c-1)!}
=\begin{cases}\pi/10,&(1,3,3),\\\pi/15,&(2,2,3).\end{cases}
$$

Multiplication by the signed Gaussian prefactor $\pm1/(128\pi^5)$ gives the two coefficients above.

## Component contractions

Expand each odd field as $A_S\,dx^S$ with the directions within $S$ in increasing order. The parity of $A_S$ is $1-|S|$ modulo two. Bring the three coefficients at each vertex to the front, keep its top exterior component, and contract the coefficient variables in the order tail, head for each edge. The signs from an edge with end masks $S,T$ are the parity of the head choices in the endpoint differences, the permutation sorting $S,T$, and $(-1)^{|S|(1-|T|)}$ to read the ordered component covariance. The signed color word already includes the permutation of the odd superfields. Its residual comparison with the component contraction is

| Graph | Surviving assignments over all heat marks | Comparison sign |
|---|---:|---:|
| Tree | 64 | $-1$ |
| $(1,3,3)$ | 29,952 | $-1$ |
| $(2,2,3)$ | 30,144 | $-1$ |

The exhaustive [Wick expansion](wick.py) includes all distributions of three external directions over four slots. The [second integral](component_integral.py) fixes three ghosts and a top form on the fourth slot. It chooses incident half-edges vertex by vertex, applies successive left derivatives, and integrates using the original grounded $\Lambda$. At times $(2,5,3,7,13,11,17)$ the two Kirchhoff polynomials are $727$ and $767$. All fourteen direct components give the tree's comparison sign. The tree heat edge integrates to one. Each theta has the same heat edge and six additional propagators, so a common propagator sign enters with even power. The tree and loop dictionary signs satisfy $\epsilon U=1$.

## Cutoffs and local jets

For $a=(\tau^2+|z_1|^2+|z_2|^2)/4>0$, the scalar time primitive is $-a^{-5/2}\gamma(5/2,a/t)$, where $\gamma$ is the lower incomplete gamma function. Differentiation gives $t^{-7/2}\exp(-a/t)$. At $a=0$ the definite integral from $\varepsilon$ to $L$ is $2(\varepsilon^{-5/2}-L^{-5/2})/5$. The [covariance check](covariance.py) uses positive cutoffs and an actual dilation and two unitary phases on the real contour. At its coordinate configuration it builds every external tensor entry before testing simultaneous contraction. On each marked graph it also compares each exterior entry with the ordinary diagonal wedge, including every zero entry.

| Graph | Contraction equations across all propagator and marked configurations |
|---|---:|
| Tree | 3,861 |
| $(1,3,3)$ | 12,771 |
| $(2,2,3)$ | 12,771 |

For every decorated graph, simultaneous contraction annihilates each difference form, hence the full external Ward identity holds at both cutoffs. The regulated pullback rescales both cutoffs. The continuous extension of the graph distributions passes these identities to each limit on compactly supported tests. Relative exterior saturation gives the diagonal wedge on total collapse. The paper's two rotation equations and one dilation equation then force the temporal and antiholomorphic jet counts to vanish, order by order. This last step uses the compactified-contact theorem of Wang and Williams. [Local-contact derivation](../../sections/all_orders.tex) · [Wang and Williams, §§3.2–3.3](https://arxiv.org/abs/2407.08667v3)

From the repository root, with SymPy and python-flint installed, run

```sh
python3 notes/5d-cs-all-orders/checks/heat_contacts/verify.py
```

The command recomputes all four checks and compares the complete result with the [saved certificate](../../verification/heat_contacts.json).
