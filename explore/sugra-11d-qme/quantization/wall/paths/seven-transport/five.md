# Five positive vector arguments and an additional momentum

Use the [point complex](../eleven-six/) with tensor coefficient $S_w E$ carrying only the linear action at determinant exponent $N$. Here $E$ is the space of first jets. Set $\lambda=(N-w_5,\ldots,N-w_1)$ and $n=\lambda_5$. The degree-five cohomology is zero with either of the following additional arguments.

| Argument | Action | Weight range |
|---|---|---|
| One closed two-form, with all its jets | Full Lie derivative | $5\le n\le\lambda_1\le12$ |
| One symmetric power $\operatorname{Sym}^u E$, $u\ge0$ | Linear part only | $4\le n\le\lambda_1\le12$ |

For instance at $N=9$ the tensor
$$
          (\det E)\otimes\Lambda^2(\Lambda^3E)\otimes\Lambda^3E
$$
has $w_1\le4$, $w_5\ge1$. Thus the first test applies directly. The proof also gives another verification of the [lowest Clifford coefficient with one current](../spin-nine/current.md).

Use determinant power $n$ and auxiliary vector indices with Young symmetry $\lambda-(n^5)$. Test the extra argument at momentum $p$ by $p\wedge\varepsilon$ for a two-form with potential covector $\varepsilon$ modulo $p$, or by $p^{\otimes u}$ in the second case. The latter momentum is held fixed under quadratic actions. Put $s=1$ in the first case, $s=0$ in the second, so $n\ge4+s$.

## The two contractions

Let $C$ be an invariant closed five-cochain. Two linear insertions leave four free momentum strips and at most $2+s$ extra covectors. This cannot supply the fifth row. Invariance and perfectness of the traceless linear algebra then imply zero on one linear insertion by Cartan's formula. Two quadratic insertions vanish by the same width argument unless $n=4+s$.

At equality use the [four-momentum shear](../spin-nine/current.md#two-quadratic-insertions) with three ordinary momenta and $p$ as row four. At the coordinate frame only the following tests can contribute, with $(e_i)^a,(e^i)_a$ dual bases and $z^i=(e^i)_a z^a$:
$$
           Y=(z^5)^2 e_j,\qquad Z=(z^5)^2e_k,\qquad
                    1\le j<k\le4 .
$$
All upper polarizations, including auxiliary ones, must be horizontal. The potential if present is $e^5$. Among the other two horizontal labels $i,l$ take $i$ to be an ordinary vector row. For $X=z^iz^l e_l-\tfrac12(z^i)^2e_i$, the three insertions commute. The common covector of $Y,Z$ gives one strip and there are three remaining momentum strips. The other $2+s$ covectors cannot fill a fifth row. Thus the triple restriction vanishes identically and for $G(Y,Z)=\iota_Z\iota_Y C$ one has
$$
          \mathcal L_XG(Y,Z)+\mathcal L_YG(Z,X)+\mathcal L_ZG(X,Y)=0 .
$$
The last two terms vanish. Shearing row $j$ or $k$ by $e^5$ fixes the inserted lower indices of $X$ and the horizontal upper indices, leaving insufficient fifth weight. A vector correction needs a fifth vector component. A potential correction needs a nonzero pairing of $e^5$ with a horizontal output. If the row is a passive symmetric power, the corresponding momentum derivative is absent.

The first term is [triangular](../eleven-six/#a-quadratic-with-triangular-action) on the number of labels $i$ in the ordinary and auxiliary polarizations. With $\mu_i$ equal to $n$ plus this number, its diagonal is
$$
               -\tfrac12\mu_i(\mu_i-1)
                  -\mathbf1_{\{f_i=l\}}\mu_i ,
$$
where $f_i$ labels the polarization of row $i$. A passive fourth row at $l$ removes the mixed Hessian only, which has no diagonal. A current at $l$ has zero potential correction on this polarization. The diagonal is nonzero in all cases. This eliminates $G$ by covariance and density.

## One active row

Put $F(Y)=\iota_Y C$ for a quadratic field $Y$. Its other four vector arguments have order at least three. Since $G=0$, on the kernel of the bracket of quadratics it satisfies
$$
                    \mathcal L_X F(Y)-\mathcal L_Y F(X)=0 .
$$
Use the [ordered five-momentum calculation](README.md#ordered-five-momentum-calculation), placing the extra momentum in row four and an ordinary vector in row five. The action on the potential in row four uses the [one-form correction](../eleven-cycle/#five-independent-momenta), hence lowers degree in row four. The symmetric-power argument has no quadratic correction. Both leave the leading action on row five unchanged. In particular a matrix unit replacing a lower fifth label on the potential by another label increases the input fifth weight and was handled earlier at fixed momentum degree. The potential is evaluated modulo the fourth frame row throughout.

The fifth weight $d$ before adding the inserted quadratic satisfies
$$
          4\le n-s\le d\le\lambda_1+3\le15 .
$$
Indeed only three other ordinary polarizations can add a fifth vector. At every such $d$ the [single-insertion matrices](replay.log) have four independent incoming rows and joint rank $920=4(70+160)$. The [ordered lifting](README.md#removing-the-single-contraction) therefore gives $F(Y)=\mathcal L_Y T$ on independent momenta. With no inserted quadratic in $T$, the five-row frame formula costs at most $s$ inverse determinants from the potential. Thus every vector momentum has order at least $n-s\ge4$, and the equality is polynomial. In the potential case the gradient identity gives a polynomial on closed two-forms. In the passive case take the homogeneous part of degree $u$ in $p$, which commutes with the equation. Alternate over the four vector slots.

Consequently $\iota_Y d_X T=\mathcal L_Y T$ and $C-d_XT$ vanishes on quadratic and linear insertions. Generation by these fields proves the assertion.
