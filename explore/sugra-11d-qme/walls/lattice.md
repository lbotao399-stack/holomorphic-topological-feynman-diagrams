# The integral string charge selected by the interval

The [K3 reduction of the wall diagrams](k3.md) fixes pairings of anomaly vectors. With a left-wall basis of separated tensor charges, those pairings admit a second integral realization in 73 of 196 charge assignments. The primitive heterotic membrane through the interval distinguishes them.

## Pairings from the six-dimensional loops

Keep the two instanton numbers $k_i$, the number $N=24-k_1-k_2$ of bulk five-branes, $p=p_1(T)$ and $x_i=\operatorname{Tr}_{248}F_i^2/120$ as in [the two-wall polynomial](k3.md#separated-five-branes-and-the-transition). Use the gravitational vector $a$, gauge vectors $b_i$ and integral charge pairing of [Kim, Shiu and Vafa (13)–(17)](https://arxiv.org/pdf/1905.08261#page=3). The tensor lattice has signature $(1,1+N)$. Comparing
$$
 \frac12\left(-\frac p4 a+x_1 b_1+x_2 b_2\right)^2
 =\frac{8-N}{32}p^2+
  \sum_{\substack{i=1,2\\\mathrm{walls}}}
     \left(\frac{k_i-12}{2}x_i^2+\frac{k_i-10}{4}px_i\right)
$$
gives
$$
  a^2=8-N,\qquad a\cdot b_i=10-k_i,\qquad
  b_i^2=k_i-12,\qquad b_1\cdot b_2=0.
$$
Assume the lattice is unimodular and $a$ is characteristic, meaning $a\cdot v=v^2\bmod 2$ for every integral charge $v$, as in [Monnier and Moore](https://arxiv.org/abs/1808.01334). These are additional global inputs.

Use the separated brane charges $e_j$, $1\le j\le N$, oriented from the left wall. A single instanton leaving it changes the loop by $-(x_1+p/4)^2/2$. For independent separated tensors impose the charge data
$$
 e_j\cdot e_k=-\delta_{jk},\qquad
 e_j\cdot b_1=1,\quad e_j\cdot b_2=0,\quad e_j\cdot a=-1 .
$$
Here $\delta_{jk}$ is the orthonormal brane metric. This assumption specifies the charges in addition to the loop polynomial. It does not require the intermediate instanton numbers in a formal decomposition to be smooth bundle sectors.

## Two possible divisibilities

Write $S=b_1+\sum_{\substack{1\le j\le N\\\mathrm{branes}}}e_j$ and $n=12-k_2=k_1+N-12$. The orthogonal complement of the $e_j$ is a unimodular plane since each $e_j$ has square $-1$. It contains $S$, $b_2$ and $-a-b_1-b_2$. Their pairings give
$$
 S^2=n,\qquad b_2^2=-n,\qquad S\cdot b_2=0,\qquad
 (-a-b_1-b_2)^2=0,\qquad (-a-b_1-b_2)\cdot S=2 .
$$
Write $-a-b_1-b_2=d u$ for a primitive null vector $u$ and a positive integer $d$. Thus $d=1$ or $2$. In either case $u\cdot S=u\cdot b_2=2/d$. The difference $S-b_2$ is orthogonal to $u$, hence parallel to it. Pairing with $S$ gives
$$
               b_2=S-\frac{nd}{2}u .
$$

* If $d=2$, put $f=u$. The basis $(f,S)$ has Gram matrix $\left(\begin{smallmatrix}0&1\\1&n\end{smallmatrix}\right)$ of determinant $-1$. Then
$$
 b_1=S-\sum_{\substack{1\le j\le N\\\mathrm{branes}}}e_j,\qquad
 b_2=S-nf,\qquad a=-b_1-b_2-2f .
$$
  The characteristic test holds on this basis and every $e_j$.
* If $d=1$, take $v$ with $u\cdot v=1$ by unimodularity. Shifting by multiples of $u$ gives $r=v^2\in\{0,1\}$. Write $S=\lambda u+2v$. Then $n=4(\lambda+r)$, and the projection of $a$ to the plane is $(2r-1)u-4v$. Its pairing with $v$ is $-2r-1$, so the characteristic condition forces $r=1$. Conversely $r=1$, $\lambda=n/4-1$ realizes all pairings whenever $4\mid n$.

These exhaust the labelled data up to lattice isometry. The second possibility has $f=(-a-b_1-b_2)/2=u/2$ outside the lattice. At $k_1=k_2=12$, $N=0$, the odd plane with diagonal entries $1,-1$ admits $a=(-3,1)$ and $b_1=b_2=(1,-1)$. It passes the local and characteristic tests but $f=(1,1)/2$ is half-integral.

## The interval and its segments

Take the extra physical input of a null membrane string coupling with level one on both ends and gravitational pairing $-2$ for [the membrane stretching between the walls](https://arxiv.org/abs/1406.0850). The independent [worldsheet anomaly](worldsheet.md#links-and-recombination) gives the corresponding levels and gravitational coefficient. The charge is orthogonal to $-a-b_1-b_2$. In Lorentzian signature two nonzero orthogonal null vectors are collinear, and level one fixes the charge to $f=(-a-b_1-b_2)/2$. Thus only $d=2$ works. For $N>0$ the same integrality follows from admitting both end segments $e_j$ and $f-e_j$ on a common brane. The replacement
$$
             e_j\longmapsto f-e_j,\qquad S\longmapsto S-e_j,
             \qquad n\longmapsto n-1
$$
changes from a left to a right description of that brane. It preserves the labelled anomaly vectors, with the brane subtracted from the right instead of the left section. The new exceptional direction has square $-1$, is orthogonal to the new section, and pairs to one with $b_2$. This is an integral change of basis.

In interval order let $C_i$ be the consecutive differences of the list
$$
          0,e_1,\ldots,e_N,f,\qquad 0\le i\le N .
$$
These are membrane charges for a common transverse position. For $N>0$, the end segments have square $-1$, interior segments square $-2$, neighbouring segments pairing $1$, and other distinct pairs zero. They sum to the null string $f$. With no brane the sole segment is $f$. For integer segment multiplicities $q_i$, the charge $Q=\sum_{\substack{0\le i\le N\\\mathrm{segments}}}q_i C_i$ has
$$
 \begin{aligned}
 Q^2&=-\sum_{\substack{1\le j\le N\\\mathrm{brane\ jumps}}}(q_{j-1}-q_j)^2,\\
 Q\cdot b_1&=q_0,\qquad Q\cdot b_2=q_N,\qquad
 Q\cdot a=-q_0-q_N .
 \end{aligned}
$$
Within this segment lattice the only primitive null charges are $\pm f$. For $Q=f$, [the supergravity-string formula (20)–(21)](https://arxiv.org/pdf/1905.08261#page=4) gives the levels $1,1$ and, with the centre removed,
$$
 c_L=3f^2-9 f\cdot a+2=20,\qquad c_R=3f^2-3 f\cdot a=6 .
$$
Restoring the four bosons and four right-moving fermions gives $24,12$. At two unbroken $E_8$ ends the two level-one current algebras use $2\cdot248/(1+30)=16$ units of the left-moving central charge. The remaining four are compatible with the K3 sector. No claim of a bound state for every signed segment sum follows from the pairing.

The [integer replay](lattice.py) checks all 196 charge assignments, the 73 extra completions before imposing $f$, and 1260 changes of section. [Output](lattice.log).
