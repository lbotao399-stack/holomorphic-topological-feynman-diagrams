# Extending the two-quadratic equation at determinant nine

Let $L_m$ denote divergence-free fields of Taylor order $m$, $\mathfrak n=\bigoplus_{m\ge2}L_m$, and use
$$
 K_2=\ker(\Lambda^2 L_2\longrightarrow L_3),\qquad
 K_3=\ker(\Lambda^3 L_2\longrightarrow L_3\otimes L_2).
$$
The second arrow takes the cyclic sum of $[X,Y]\otimes Z$. Let $M$ be a module of polynomial spatial types, so that the $L_m$ action lowers spatial degree by $m-1$, with finite-dimensional pieces. Take the determinant-nine component throughout. A linear-equivariant map $G:K_2\to M$ extends to a relative two-cocycle exactly when
$$
 \left.\big(\mathcal L_XG(Y,Z)+\mathcal L_YG(Z,X)
                       +\mathcal L_ZG(X,Y)\big)\right|_{K_3}=0.       \tag{1}
$$
Here $\mathcal L$ is the given action. Each contraction of $K_3$ lies in $K_2$, so (1) is well defined. On the restriction, coboundaries have the form
$$
         \left.(\mathcal L_X F(Y)-\mathcal L_Y F(X))\right|_{K_2}
                       \qquad (F:L_2\to M).
$$
In particular the restriction modulo these changes detects the entire relative two-cohomology.

## The required third cohomology

Write $k$ for total Lie weight, counting $L_m$ with weight $m-1$. For trivial coefficients the third cohomology of $\mathfrak n$ vanishes at $k>3$ in all highest types $\lambda$ with $\lambda_1\le9$, using the [covariant momentum convention](../../compatibility.md#dimension-independent-of-the-differential). To prove it, the positive part has at most three rows by the three momentum strips. The negative part has size at most three from the output labels. At most two negative entries are covered by the following finite calculation. Three negative entries are treated below.

Use the [character calculation](../../pairrank.py) for $C^j=\Lambda^j\mathfrak n^*$ in degrees $j=1,2,3$, with duals taken at fixed weight. The incoming differential to $C^3$ has multiplicity rank $\dim C^2-\dim C^1$ in each type at $k>3$, by [quadratic presentation](quadratic-presentation.md) and generation. Thus the outgoing rank required is
$$
                \dim C^3-\dim C^2+\dim C^1.
$$
Use the [three-to-four differential](../../pairrank.cpp) and its [highest polynomial evaluations](../../compatibility.md#highest-polynomials-and-the-vector-bracket). The [driver](lattice-pair.py) tests every $\lambda=(c,b,a,-e_2,-e_1)$ with $9\ge c\ge b\ge a\ge0$, $e_1\ge e_2\ge0$, $e_1+e_2\le3$, and $k=|\lambda|>3$ where $|\lambda|$ denotes the signed sum. At 26 weights the required rank is zero. In the others the totals are
$$
\begin{array}{c|r|r|r|r}
 e_1+e_2&\text{weights}&\dim C^3&\text{incoming}&\text{outgoing}\\\hline
 0&213&9521&98&9423\\
 1&209&13600&172&13428\\
 2&408&12800&160&12640\\
 3&368&2991&0&2991 .
\end{array}
$$
At three inputs only sparse elimination is used. The permutation and raising projectors are defined over the localization at either prime $127,113$. Each modular rank is therefore a lower bound for the rational rank by the same argument as in the cited test. The complex identity gives the other inequality. The [record](lattice-pair.log) checks equality separately at every weight.

## Three negative entries

Now the weight is $(c,b,-1,-1,-1)$. Each of the three output labels is external. Split the five directions into the first two and the last three. Write $p_i=(x_i,y_i)$ for momentum and $u_i=(v_i,w_i)$ for the corresponding polarization, with $x_i(v_i)+y_i(w_i)=0$. A highest polynomial is necessarily
$$
         P(x_1,x_2,x_3)\det(w_1,w_2,w_3),
$$
where $P$ is symmetric in the three momentum slots by alternation. Each slot has order at least two. Indeed the external weight uses the determinant on exactly the last three directions and the remaining columns use only the first two, by the [same highest tensor rule](quadratic-presentation.md#highest-two-cochains).

On four exponential inputs take multidegrees $d_i\ge2$. For $i\ne j$ let $f_{ij}$ be the coefficient in $P(x_i+x_j,x_l,x_m)$ of degrees $d_i,d_j-1,d_l,d_m$ in $x_i,x_j,x_l,x_m$, where $l,m$ are the remaining labels. It is separately symmetric in the indicated numbers of copies, with joint symmetry on the copies of $x_i,x_j$ by polarization of their merged slot. Let $D_i=(-1)^i\det(w_1,\ldots,\widehat w_i,\ldots,w_4)$. The cocycle equation is
$$
     \sum_{\substack{1\le i\le4\\\text{deleted slots}}}D_i
          \sum_{\substack{j\ne i\\\text{bracket partners}}}
                     f_{ij}\big(x_j(v_i)+y_j(w_i)\big)=0.           \tag{2}
$$
In the bracket the component keeping $u_j$ is $p_j(u_i)u_j$, accounting for the degree $d_j-1$. Moving the surviving polarization into its original position gives the indicated alternating cofactor up to a common sign.

For generic momenta vary each $v_i$ subject to incidence with $w_i$ fixed. It follows that
$$
         \sum_{\substack{j\ne i\\\text{bracket partners}}}f_{ij}x_j
                =c_i x_i,
$$
for scalars $c_i$ depending only on the $x$ entries. Now put
$$
           A_i=\sum_{\substack{j\ne i\\\text{bracket partners}}}
                         f_{ij}y_j-c_i y_i.
$$
Equation (2) gives $\sum_{\substack{1\le i\le4\\\text{deleted slots}}} D_i A_i(w_i)=0$ for arbitrary $w_i$, since the $v_i$ can always be chosen. Taking a pair of the $w_i$ equal, and completing to three independent vectors, shows that the corresponding $A_i$ are equal. The four $y_j$ vary independently. Hence for each $j$ there is a common coefficient $f_j=f_{ij}$ for all $i\ne j$, with $c_j=-f_j$, and
$$
          \sum_{\substack{1\le j\le4\\\text{momentum labels}}} f_j x_j=0.
$$
For fixed $j$, the tensor of $f_j$ is symmetric in the $d_j-1$ copies of $x_j$ together with the $d_i$ copies of any other $x_i$, by using $f_{ij}$. Since $d_j-1\ge1$, these symmetries generate full symmetry. Put all $x_i$, $i\ne j$, equal to one common covector independent of $x_j$. The last vector identity gives $f_j=0$ there. By continuity take also $x_j$ equal to that common covector. Full symmetry and polarization give $f_j=0$ identically. At $k>3$ every term of $P$ has at least one slot of order $a\ge3$, since its total degree is $k+3$. Splitting this slot as $d_i+d_j-1=a$ with $d_i,d_j\ge2$ detects it in an $f_{ij}$. This proves the vanishing.

## Extension and detection

Filter cochains by total weight in their vector arguments. The bracket differential preserves it, and the action differential strictly raises it. Extend $G$ equivariantly to all pairs of quadratics. In weight three its differential consists of the action part. By (1) it lies in the image of the bracket differential on a quadratic and a cubic, so a weight-three correction exists. At every later weight the remaining error is closed under the bracket differential by the complex identity. The passive coefficient at this weight is polynomial. If its spatial type is $\mu$, the vector cochain has complementary highest weight $(9-\mu_5,\ldots,9-\mu_1)$, whose first entry is at most nine. The preceding trivial-coefficient calculation therefore removes the error by an equivariant correction. This terminates since the coefficient has nonnegative degree $45-k$.

Conversely closure on three quadratics gives (1). If the restriction is a coboundary, subtract that coboundary after extending $F$ by zero on other orders. The remaining weight-two part annihilates $K_2$, so remove it by a one-cochain on $L_3$. At larger weights use the trivial-coefficient second cohomology vanishing from [quadratic presentation](quadratic-presentation.md) in the same filtration. This proves detection.
