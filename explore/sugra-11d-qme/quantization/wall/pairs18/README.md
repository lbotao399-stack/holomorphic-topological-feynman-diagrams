# All two-row colours at eighteen letters

Let $T_k$ be the symmetric average of the ordered adjoint trace of length $k$. Use the inverse invariant form for the pairing. Extend the [previous colour model](../support/README.md) by the two highest vectors
$$
 G_j(X,Y)=\sum_{i=0}^{j}(-1)^i\binom ji
 \big\langle T_8(X^{7-i},Y^i,-),T_{12}(X^{11-j+i},Y^{j-i},-)\big\rangle,
 \qquad j=5,6.
$$
They have weights $(18-j,j)$. Under $Y\mapsto Y+tX$ the derivative contributions of summands $i$ and $i+1$ cancel by $(j-i)\binom ji=(i+1)\binom j{i+1}$. These are the same two-row projections as the earlier $G_3$.

Evaluation at eighteen letters is now an isomorphism on **every ordinary shape of at most two rows**. Indeed $0\le j\le3$ is covered by the [scalar comparison](../support/README.md). For $4\le j\le9$ use the [one-vector injection](../h1/README.md) for the old model. The [character check](verify.py) finds equal dimensions except at $j=5,6$, where the source is one short in each case. It suffices to separate the two new vectors from the old image.

On the Cartan, terms with a nonsingleton Lie word vanish. For roots $r,s$ the new test is, up to a common nonzero factor,
$$
 \sum_{r,s\,\mathrm{roots}}
 (r,s)\big(r(X)s(Y)-r(Y)s(X)\big)^j r(X)^{7-j}s(X)^{11-j}.
$$
Indeed the adjoint trace on commuting arguments is the sum over root weights. With one marked slot all other weight components of that slot give zero. The formula follows by expanding the binomial.

For the old unbracketed model, tensor each high type $(a,b)$ with the even-row metric types $(18-a-b-d,d)$, for even $d$ between zero and $(18-a-b)/2$. The binary Clebsch–Gordan rule gives one copy just when
$$
 0\le j-b-d\le\min(a-b,18-a-b-2d).
$$
Two octics use $(16-i,i)$ with $i=0,2,4,6,8$. The symmetric eighteenth power and the earlier $(15,3)$ have no component at the tested shapes. The table gives all contributing families, followed by the rank including the final column $G_j$.

| Shape | Metrics | $C_8$ | $C_{12}$ | $C_{14}$ | $M_{(6,6)}$ | $M_{(10,4)}$ | Two octics | Cartan rank | Full rank |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $(13,5)$ | 0 | 3 | 1 | 0 | 0 | 1 | 1 | $6+1=7$ | $181+1=182$ |
| $(12,6)$ | 1 | 3 | 1 | 0 | 1 | 2 | 2 | $10+1=11$ | $345+1=346$ |

Use the [earlier Cartan procedure](../h1/README.md#removing-the-orthogonal-relations) for the old columns and the same fourteen fixed samples for the final column. In [columns.txt](columns.txt) the first fields are the base-36 shape, the zero-based family index in table order and the column count. Each permutation acts on zero-based positions down successive Young columns. The [evaluation](verify.py) alternates each column independently and tests all pivots modulo $1009$. All denominators are units there, so these ranks are lower bounds over characteristic zero.

Run `bash replay.sh | cmp - replay.log` with Python 3 and NumPy. The comparison is at the initial letter count. Independence of the first brackets at nineteen requires further tests.
