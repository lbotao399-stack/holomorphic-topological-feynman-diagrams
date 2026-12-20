# Four highest-root lines with vacuum output

For coprime $N,M\ge2$, take the [simple relative algebra](fusion.md) and the positive exchanges $\sigma_1,\sigma_2,\sigma_3$ on the vacuum multiplicity space of four copies of $\theta=e_1-e_N$. Use
$$
 q=N+M,\qquad t=N/q,\qquad v=\exp(\pi\mathrm i t),\qquad r=v^2,
 \qquad a=\exp(-\pi\mathrm i h_\theta),\qquad a^2=r^{-N}.
$$
Here $h_\theta=1-NM/q$. We calculate a recoupling matrix $F$ taking the channels of the first pair to those of the middle pair. Use a single simultaneous basis change on the multiplicity space. The choice of the second basis is fixed by transporting the first through the positive half turn of the first three strands, multiplied by $a^{-2}$. The calculation needs only [two-line exchange](exchange.md) and the ribbon structure in [the braid calculation](braid.md).

## Entries

Write $[j]=(v^j-v^{-j})/(v-v^{-1})$. The ribbon dimensions needed below are
$$
 \delta=[N-1][N+1]=[N]^2-1,\qquad
 x=\frac{\delta[N-2][N+2]}{[2]^2},\qquad
 y=\frac{[N]^2[N-1][N+3]}{[2]^2},\qquad
 z=\frac{[N]^2[N+1][N-3]}{[2]^2}.
$$
Use the following rows in order, omitting each inapplicable row. For the two possible $\theta$ vertices, $+$ and $-$ denote the symmetric and antisymmetric orders of the screened block. The two signs of a four-point channel refer to the first and last pair. Write $\lambda=2e_1-e_{N-1}-e_N$ and $\lambda^*=e_1+e_2-2e_N$.

| Even channel | Condition | Diagonal of $D$ | Diagonal of $W$ |
|---|---|---|---|
| Vacuum | always | $a^2$ | $1$ |
| $\theta$, $++$ | always | $a$ | $\delta$ |
| $\theta$, $--$ | $N,M\ge3$ | $-a$ | $\delta$ |
| Even combination of $\lambda,\lambda^*$ | $N,M\ge3$ | $-1$ | $2x$ |
| $2\theta$ | $M\ge4$ | $r$ | $y$ |
| $e_1+e_2-e_{N-1}-e_N$ | $N\ge4$ | $r^{-1}$ | $z$ |

Let $e$ be the first coordinate vector and $u$ the column with every entry $1/\delta$. Form the matrix $K$ with columns
$$
 e-u,\qquad (D-D^{-1})u.
$$
Keep just its first column if $\min(N,M)=2$. On the even part the answer is
$$
 \boxed{F=I-2K(K^{\mathsf T}WK)^{-1}K^{\mathsf T}W,\qquad
 \sigma_1=\sigma_3=D,\qquad \sigma_2=FDF .}
$$
The transpose uses no complex conjugation. For $N,M\ge3$ there is also the odd part, in order $\theta$ with $+-$, $\theta$ with $-+$ and the odd combination of $\lambda,\lambda^*$. There
$$
 \boxed{
 F=\begin{pmatrix}
 -1/2&-1/2&-1\\
 -1/2&-1/2&1\\
 -1/2&1/2&0
 \end{pmatrix},\qquad
 \sigma_1=\operatorname{diag}(a,-a,-1),\quad
 \sigma_3=\operatorname{diag}(-a,a,-1),\quad
 \sigma_2=F\sigma_1F .}
$$
The total dimensions are $2$ at ranks $2,3$ in either order, $3$ for all other pairs with minimum two, $8$ with minimum three and $9$ with both ranks at least four.

## Charge conjugation and transport

The transformation $J_i\mapsto-J_{N+1-i}$ preserves the relative algebra. In the [ordered Miura operator](screening.md) it takes the formal adjoint times $(-1)^N$, since the adjoint reverses the order of the factors and sends $\partial$ to $-\partial$. After commuting derivatives to the right this acts within the differential algebra of its coefficients, fixes the stress tensor and preserves the unique maximal proper graded ideal. It sends each simple label to its reversed negative and fixes $\theta$. Choose its action on the top of every fixed label to be the identity. Transporting intertwining operators by this involution commutes with their products and analytic continuation, hence with every crossing.

On the diagonal three-point vertices it reverses the simple-root labels. At $N=2$ this is the identity. For $N\ge3$ it exchanges the two [ordered chambers](exchange.md#ground-integral-on-the-diagonal) with the same positive top value. On every other fixed trivalent channel the nonzero top amplitude gives sign $+$. On a pair with intermediate label $\lambda$ it exchanges the two conjugate labels. The even and odd decompositions and both outer exchange matrices now follow from the two-line phases. All the displayed entries of $D$ are distinct. Indeed $r$ and $a^2$ have order $q$, and for $N,M\ge3$ coincidences with $r^{\pm1}$ would require $q$ to divide one of $N\pm1,N\pm2$. With minimum two the only extra eigenvalue is $r$ when $N=2$ or $r^{-1}$ when $M=2$, and $a$ is minus its inverse.

Let $D$ temporarily denote $\sigma_1$ in either part and write $S=\sigma_2$. The first three objects fuse to $\theta$, so balancing gives
$$
 (DSD)^2=(DS)^3=\exp(2\pi\mathrm i(h_\theta-3h_\theta))I=a^4 I.
$$
Since $DSD$ exchanges the two braid generators by conjugation,
$$
 F=a^{-2}DSD,\qquad F^2=I,\qquad FDF=S=a^2D^{-1}FD^{-1}.
$$
In particular this fixes the recoupling convention independently of a choice of screened four-point contours.

## The vacuum row and column

Return to the even part. The [proof of Huang, Theorem 4.5](https://arxiv.org/abs/math/0502533v2) identifies the trace of double braiding with the modular matrix divided by its vacuum entry. Taking the other label to be the vacuum gives the ribbon dimension. Thus [the determinant ratio](fusion.md#identification-and-the-sheet-polynomial) at the vacuum spectator, by the Weyl denominator, gives for a label $\nu$
$$
 \dim(\nu)=\prod_{\substack{1\le i<j\le N\\\mathrm{sheet\ pairs}}}
 \frac{[\nu^i-\nu^j+j-i]}{[j-i]}.
$$
Cancelling common factors yields $\delta$ for $\theta$, $x$ for either of $\lambda,\lambda^*$, $y$ for $2\theta$ and $z$ for the last channel. None of the factors of an allowed label vanishes, since each argument is between $1$ and $q-1$.

Let $P_j$ on $\theta\otimes\theta$ project onto the eigenspace of the $j$th entry of $D$. Its trace is $W_{jj}$, including both conjugate labels at $-1$ and one copy of $\theta$ at each of $a,-a$ when both occur. On four lines its middle-pair action is conjugate by $F$ to its first-pair action. Evaluation between the vacuum pairings at $12,34$ gives
$$
 F_{0j}F_{j0}=\frac{\operatorname{tr}P_j}{\delta^2}=\frac{W_{jj}}{\delta^2}.
$$
Indeed the outer cups and caps close the two strands of $P_j$, giving the ribbon trace. The same closure of the identity is two loops, giving $\delta^2$. Restricting to the even sector loses no term, since the vacuum pairing is even.

At the vacuum entry $FDF=a^2D^{-1}FD^{-1}$ therefore gives
$$
 F_{00}=\frac{a^2}{\delta^2}\operatorname{tr}(DW)=\frac1\delta .
$$
The last trace closes a single positive crossing, hence is the twist $a^{-2}$ times $\delta$. Equivalently substitute the table and $a^2=r^{-N}$. Rescaling each other coordinate now gives
$$
 Fe=u,\qquad e^{\mathsf T}F=u^{\mathsf T}W.
$$

## Why two columns suffice

The identities for $F$ show that it interchanges the two columns in each of
$$
 (e,u),\qquad (Du,D^{-1}u).
$$
For the second pair apply $FDF$ to $e$ and use $De=a^2e$. On rows it interchanges the corresponding transposes times $W$, by the same argument. Let $m$ denote the number of even channels. The determinant is
$$
 \det F=a^{-2m}(\det D)^3.
$$
For $m=2,3$ this is $-1$. Indeed at $m=2$, $a^5=-1$, and at $m=3$ the last eigenvalue is $-a^{-1}$. The independent columns $e,u$ already give a positive and a negative eigenvector. Thus the negative eigenspace has dimension one.

For $m=5,6$ the determinant is $+1$. At $m=5$ the extra entry $r$ or $r^{-1}$ has cube $a^{-2}$, and at $m=6$ their product is one. The four columns $e,u,Du,D^{-1}u$ are independent by the Vandermonde determinant on any three nonvacuum rows. This gives two positive and two negative eigenvectors. At $m=5$ the negative multiplicity is therefore two.

At $m=6$ suppose instead that there are four negative eigenvectors. The positive eigenspace then has basis $e+u,(D+D^{-1})u$. Each has identical last two coordinates, so the last two rows of $F+I$ agree. Number rows from zero. For $j=1,2,3$ subtract rows $4,5$ of $FDF=a^2D^{-1}FD^{-1}$ in column $j$. This gives
$$
 (r^{-1}-r)F_{4j}=(r^{-1}-r)\frac{a^2}{D_{jj}}F_{4j}.
$$
Hence $F_{4j}=F_{5j}=0$ for all three $j$. But then $(F^2)_{4j}=F_{40}F_{0j}\ne0$. This excludes four negative eigenvectors.

The columns of $K$ and rows of $K^{\mathsf T}W$ thus span the right and left negative eigenspaces. These pair nondegenerately since $F^2=I$. Consequently $K^{\mathsf T}WK$ is invertible and the negative spectral projector is $K(K^{\mathsf T}WK)^{-1}K^{\mathsf T}W$. This proves the even formula.

## The three odd channels

Write $J=\operatorname{diag}(a,-a)$ and decompose the middle exchange as
$$
 S=\begin{pmatrix}U&b\\c&w\end{pmatrix}
$$
with $U$ of size two. Adding the braid equations for $S$ with the two outer generators $\operatorname{diag}(J,-1),\operatorname{diag}(-J,-1)$ gives
$$
 JUJ=-bc,\qquad bw=wc=0,\qquad w=-w^2 .
$$
If $w\ne0$ then $b,c,U$ vanish, contradicting invertibility. The difference at the last diagonal entry gives $cJb=0$. Since $S$ is conjugate to $\sigma_1$ its trace is $-1$, so $cb=a^2$. Thus $b_1c_1=b_2c_2=a^2/2$. A diagonal change of basis gives $b=(a,a)^{\mathsf T}$ and $c=(a/2,a/2)$. Substitution in $F=a^{-2}\sigma_1S\sigma_1$ gives the odd formula.

## Independent comparison

Run `python3 -IB scatter.py | cmp - scatter.log`. The [calculation](scatter.py) checks all 62 coprime ordered pairs from two through eleven, including the [two-screening matrix](recouple.md) whenever one rank is two. In ten cases it also constructs an invertible matrix $H$ over the cyclotomic field between these formulas and the [projected paths](braid.py), and tests
$$
 \sigma_i^{\rm path} H=H\sigma_i^{\rm ribbon},\qquad i=1,2,3.
$$
In path coordinates take the even columns $\delta P_j F e$ with $P_j$ acting on the first pair. For the odd columns take any nonzero joint $(a,-a)$ eigenvector $b$ of the two outer crossings and then $-2P_{-a}Fb,-2P_{-1}Fb$, writing the subscript here for the first crossing eigenvalue. The [log](scatter.log) also compares the traces of words $(1,-2)$ and $(1,2,-3,2,-1,-1,3,2,-3,-2,1,3)$, with a negative index denoting an inverse.

Independent calculation by Codex `bulk_four`.
