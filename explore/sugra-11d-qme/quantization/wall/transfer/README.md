# The two-row type $(10,4)$ at twenty-two letters

Use the [ordinary generators and free Lie filtration](../action22/README.md#the-long-words). On the [scalar support](../shear8.md) at twenty-two letters the ordinary type has height at most eight. We prove that the action is injective on this support.

## Removing a row of ten singletons

Let $M=S_{(10,4)}L$. In the ordered slot realization retain the submodule $M'$ on which evaluation of any eleven slots on the abelianization, symmetrized in any ten of the eleven, is zero. Such evaluations commute with the Lie algebra action. In the splitting $L=V\oplus J$, let $k$ count the long slots, those in $J$. The restriction defining $M'$ removes exactly the singleton shapes with first row ten at $k<4$. Indeed the component with any prescribed long slots can be selected after the evaluation. Symmetrizing ten positions detects every type of first row at least ten, by the branching rule, and ten is the largest possible row. In particular $k\ge1$ in $M'$.

The original action kernel already has coefficients in $M'$. Repeat the [equal-letter argument](../action22/six.md#six-singleton-positions) with ten equal letters $x$ and twelve remaining letters $w_i$. The minimum number of slots other than the isolated $x$ is four. Their slot type there is symmetric. At five slots the new type $(4,1)$ receives a nonzero multiple of the projection of the weighted sum from the four-slot equation. To check the coefficient, write $[x,u]=x_1u_2-x_2u_1$ for a two-row determinant in this paragraph. Replacing one $x$ by $v$ and summing defines the transfer from $v\otimes u^4$ by differentiation of $x_1^6[x,u]^4$. On $v\otimes u^4-u\otimes u^3v$ it gives
$$
           -11 x_1^6[x,u]^3[u,v].
$$
This tests the $(4,1)$ summand. The symmetric summand vanishes in cyclic coinvariants because $\sum_i p_i=0$, as in the equal-letter argument. Projecting the marked slot to the abelianization and deleting a letter in the cyclic word excludes a further singleton. This proves the assertion before passing to any homology group.

## Filtering the action complex

Compute $H_1(L;M')$ by the Chevalley–Eilenberg complex. Count a total of $t$ occurrences of $U$ in all long words, including the Lie algebra arguments of the chains. A single $V$ counts zero. Filtration by at least $t$ is preserved, since $[V,V]$ raises this count and the actions on $J$ preserve or raise it. The associated graded Lie algebra is the semidirect product of the abelian $V$ and the free Lie algebra $G$ on $U$. Here $V$ acts on $U$ by multiplication in the symmetric factor. Write $M'_j$ for the coefficient part of degree $j$ on this associated graded.

In the split complex first use chains for $G$, then the abelian Koszul complex for $V$. For $G$ the two terms at total degree $t$ are
$$
               U\otimes M'_{t-1}\longrightarrow M'_t .
$$
Indeed the inclusion of the generator resolution into the free Lie chains is a quasi-isomorphism by the tensor algebra resolution. It is $V$-equivariant because $V$ preserves $U$. The degree-one homology of the total complex injects into
$$
     \ker\big((U\otimes M'_{t-1})_V\longrightarrow(M'_t)_V\big)
$$
on the stipulated letter support. The possible preceding group in the exact sequence of this two-term complex is $H_1(V;M'_t)$. At $k$ long slots the ordinary degree apart from the singleton partners is $8+k$. The [dimension shift](../action22/README.md#the-long-words) allows this preceding group only for $8+k=1+2t$ with a factor $\Lambda^{1+2t}V$. That factor has height at least nine, which the support excludes by branching. The same calculation applies to subrepresentations because each long-word functor is a direct summand of the tensor power on its occurrences of $U$. The partner slots have trivial $V$-action.

Use the [labelled polynomial model](../action22/small.md#passing-to-free-generators-of-the-derived-ideal) for $(U^{\otimes t})_V$, embedding each $U$ in $V\otimes\operatorname{Sym}V$ and imposing $\sum_i p_i=0$. Its only possible kernel has a factor $\Lambda^{2t}V$ in degree $2t=8+k$, again excluded. Thus it suffices to prove injectivity in these polynomials. Label the $t$ occurrences and keep the full multilinear slot factors with the corresponding tensor coefficients. This is faithful by averaging over the label permutations. The action by a generator $u_i$ brackets it into each long word in turn. On a singleton partner $v$ it inserts
$$
                            [u_i,v]=-p_i(v)u_i .
$$
Both operations have the same total $t$. In the source the necessary bounds are
$$
              1\le k\le t-1,\qquad 2t\le8+k,
              \qquad 2\le t\le7.
$$
The total degree in the $p_i$ is $8+k-t$ and each occurrence has at least one symmetric letter before imposing the sum relation. When shifting $p_i$ to $p_i+c_i z$ with $\sum_i c_i=0$ and $s$ nonzero $c_i$, the degree in the new symmetric variable $z$ is at most $8+k-2t+s$.

## Six and seven occurrences of $U$

Suppose $t\ge6$ and consider the smallest nonzero $k$ in the polynomial kernel. The only pairs $(k,t)$ are $(4,6),(5,6),(6,7)$. The action on the long slots alone vanishes. With $t=k+1$ the bracket of any two labels forces symmetry under their transposition, since all words are singletons in the $U$ labels. For $(4,6)$ the [excess-two argument](../sixteen/action.md#relative-degree-two-without-a-table) allows only symmetric and alternating long slots. The latter are excluded by slot height two. Thus in every case the $k$ long slots are symmetric.

Keep the equation at $k+1$ long positions in type $(k,1)$ modulo the diagonal action on those positions. It tests the insertion of $u_i$ weighted by $p_i(v)$, since the original coefficients with $k+1$ long positions give diagonal relations. For $(4,6)$ use $c=(-4,1,3,0,0,0)$. For $t=k+1$ use $c=(1,-1,0,\ldots,0)$. Shift by $c_i z$ and take one degree above the highest input degree in $z$. The resulting weighted insertion, on the multilinear kernel of the action on the $k$ symmetric slots, is injective after projection to the $(k,1)$ coinvariants. For $t=k+1$ this just sends the symmetric line on $t$ labels to the nonzero standard vector $c$, with no diagonal relations possible on $t$ singletons.

For $(4,6)$ a direct verification uses the cyclic word of the [symmetric-slot argument](../action22/six.md). Its symmetrized product has one bracket and four singletons on the six labels. Indeed adjoining the actor to a product of four words under the symmetrization map gives this cyclic product, and the cyclic invariant representative is uniquely determined by its coinvariant class. Write $a_{ij}=-a_{ji}$ for its bracket coefficients, modulo $a_{ij}=z_i-z_j$ from diagonal action. The cyclic derivative selecting a first letter $\ell$ has bracket coefficients
$$
                    a_{ij}+a_{j\ell}+a_{\ell i}
$$
on the remaining labels, up to the common normalization of the cyclic representative. This follows by rotating the marked singleton to the front. When $\ell$ belongs to the bracket, the two terms of that bracket put its other letter on opposite sides of the remaining symmetric product, giving the commutator with that product. The symmetric projection of the weighted insertion is zero in coinvariants by $\sum_i c_i=0$. If its $(4,1)$ projection also vanishes, abelianizing the inserted slot shows the cyclic derivative has zero cyclic class whenever $c_\ell\ne0$. Its triangle sums are those of $a$ on triples avoiding $\ell$. All triples except possibly the support of $c$ are tested. The missing triangle is the signed sum of three tested triangles through a fourth vertex. Therefore all triangle sums vanish, which makes the original class zero.

It remains to check the transfer of the singleton partners, which need not have a fixed shape. Use two row variables $y=(y_1,y_2)$ for the $k$ symmetric long slots and put the $N=14-k$ singleton letters in the first two rows of a three-row polynomial. The third row is the symmetric variable $z$ of degree $d\le8+k-2t+s\le3$. Write $E_{ij}$ for moving one letter from row $j$ to row $i$ and summing. The projection of the inserted slot to $(k,1)$ contracts its two-row index with one long index by the determinant. It therefore acts on the partner coefficient by
$$
                     \partial_{y_1}E_{32}-\partial_{y_2}E_{31}.
$$
The label map already proved injective factors from this row operation by the multiplicity-one decomposition of a symmetric power times one slot.

Fix a three-row type $\rho$ on partners and $z$. The two partner rows have shape $(N-b,b)$ with
$$
 L=\max(0,4-k,\rho_3,N-\rho_1)\le b\le
 H=\min(4,\rho_2,N-\rho_2)
$$
by interlacing and the horizontal $k$-strip giving $(10,4)$. After transfer the range is
$$
 L'=\max(0,4-k,\rho_3,N-1-\rho_1),\qquad
 H'=\min(3,\rho_2,N-1-\rho_2).
$$
Each source $b$ maps to $b$ and $b-1$ whenever these are in range, with nonzero coefficients. Indeed each interlaced corner has nonzero three-row lowering coefficient by the Gelfand–Tsetlin formula. For the two-row coupling use variables $x=(x_1,x_2)$ on the symmetric factor of the partner representation, omitting its determinant power. Put $n=N-2b$, $r=4-b$. On the highest vector
$$
                    y_1^{k-r}x_1^{n-r}[y,x]^r
$$
the branch keeping $b$ acts by $\partial_{y_1}\partial_{x_2}-\partial_{y_2}\partial_{x_1}$ with coefficient $r(k+n-r+1)$. The other acts up to sign by $x_1\partial_{y_1}+x_2\partial_{y_2}$ with coefficient $k-r$. Each coefficient is nonzero on its indicated branch.

This two-diagonal matrix is injective unless $H'<H$ and $L'=L$, since otherwise one of the diagonals gives a triangular minor on all columns. The first inequality requires $\rho_2\ge4$ because $N\ge8$. The equality requires $N-\rho_1\le\rho_3$ since $k\ge4$, giving $\rho_2\le d$ by $|\rho|=N+d$. This contradicts $d\le3$. The highest input coefficient must therefore vanish, proving the assertion for $t\ge6$.

## Two through five occurrences

A test of two simultaneous momentum directions resolves the couplings between different numbers of long slots. Write $A,B$ for the two row variables of the slot representation. In the symmetric algebra on these rows keep weight $(10,4)$ and impose the highest-weight equation $E_{12}=0$, acting on both the singleton partners and the Lie words. This selects exactly the slot functor $S_{(10,4)}$. As before, $E_{ij}$ moves one letter from row $j$ to row $i$ and sums over all choices.

Use the following shifts of the momentum variables, leaving their originals as additional variables. The $z$ direction is row three. The $w$ direction, when present, is row four.
$$
 p_i\longmapsto p_i+c_i z+d_i w,\qquad
 \begin{array}{c|c|c}
 t&c&d\\ \hline
 2&(1,-1)&\\
 3&(1,3,-4)&\\
 4&(1,3,9,-13)&(5,-2,1,-4)\\
 5&(1,3,9,-13,0)&(5,-2,1,-4,0).
 \end{array}
$$
As the shifts have sum zero, this defines an injection, with the original polynomial recovered at $z=w=0$. Take the part of largest total degree $14-k+\deg_z+\deg_w$ in the singleton partners and the shifted rows. Inserting a long word by the original $p_i$ decreases this degree. Bracketing in a long slot preserves it, as does insertion by a shifted row. Thus in this degree the two simultaneous equations are

1. $E_{12}=0$ on the partner and long rows together.
2. The sum of adjoints on the long words and insertion of the actor $u_i$ into row $\ell=1,2$ with coefficient $-c_i E_{3\ell}-d_i E_{4\ell}$ on the partner and shifted rows is zero, summed over the two rows and the actor.

Dropping the tensor conditions of membership in $U$ enlarges the source. We retain the labelled words, the singleton restriction of $M'$, and the following necessary shape conditions. By the symmetric Cauchy decomposition of the partner and shifted rows, each ordinary letter type $S$ on these rows is coupled to the same type for the row group $\mathrm{GL}_3$ or $\mathrm{GL}_4$. This decomposition is respected by the two equations, since they act on the letters of these rows only through the $E_{ij}$. All unused tensor factors are spectators. By branching $S$ is contained in one of the 73 types of the [scalar support](../action22/README.md). With $s=\min(t,4)$ the number of shifted labels, its size satisfies
$$
         15-t\le 14-k\le |S|\le 22-2t+s.
$$
The lower bound uses $k\le t-1$. The upper bound follows since each of the $t-s$ unshifted labels initially contributes at least one symmetric letter, and the additional $t$ vector factors from $U$ lie outside these rows.

For $t=4,5$, inside a fixed four-row type first take the largest degree $14-k+\deg_z$. Insertion by $w$ then drops out. Branching from four to three rows gives all interlacing three-row shapes. The same bounds apply to a three-row shape admitting a source. A full rank for every such three-row type precludes the original four-row kernel. We test the complete four-row equations on every shape whose restriction contains even one unresolved three-row type.

## The matrices

Use $t$ labelled generators with one reserved as actor. Partition the others into $k$ nonempty blocks. In each block use every right-nested bracket ending in its largest label, and choose a row $A$ or $B$ for that word. These are the usual multilinear free Lie bases, as follows by Jacobi and projection to associative words ending in the largest label. The long row monomials commute. To bracket the actor into a word, prepend the actor unless it is now the largest label. In that case expand the old word associatively, append the actor to each term and take its negative.

For the other rows use Gelfand–Tsetlin patterns of top row $S$. Their row of length two is $(a,b)$ with
$$
  a+b=14-k,\quad b\le4,\quad
  a\le\begin{cases}9&k<4,\\10&k\ge4.\end{cases}
$$
The row of length one is $(a-j)$, where $j=4-b$ minus the number of long words in row $B$. Keep $0\le j\le a-b$. Thus the total two-row weight is indeed $(10,4)$. The raising operator on this pattern decreases $j$ by one with coefficient $j(a-b-j+1)$. It also acts by moving each long word from $B$ to $A$ in turn. In the action equation use the standard lowering formula. For pattern entries $g_{\ell j}$ put $L_{\ell j}=g_{\ell j}-j$. The coefficient of decrementing $g_{\ell j}$ under $E_{\ell+1,\ell}$ is
$$
 \frac{\prod_{r=1}^{\ell-1}(L_{\ell j}-L_{\ell-1,r})}
      {\prod_{r\ne j,\ 1\le r\le\ell}(L_{\ell j}-L_{\ell r})}.
$$
Omit noninterlacing results. Compute other lowerings by $E_{ij}=[E_{i,i-1},E_{i-1,j}]$ for $i>j+1$. All denominators are invertible modulo $1009$.

The [matrix construction](check.py) stacks the two equations, keeping the actor label for the raising rows and summing over actors for the action rows. The [modular elimination](rank.cpp) proves lower bounds on the rational ranks. An unresolved three-row shape is passed to the four-row step irrespective of the reason for its rank loss.

| $t$ | Three-row blocks | Columns | Unresolved three-row blocks | Four-row blocks tested | Columns | Four-row rank |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 81 | 162 | 0 | | | |
| 3 | 104 | 1,215 | 0 | | | |
| 4 | 120 | 7,556 | 10 | 16 | 26,232 | 26,232 |
| 5 | 112 | 35,210 | 18 | 24 | 156,400 | 156,400 |

This eliminates every leading term. Together with the calculation for $t\ge6$, the filtered homology vanishes on the given support. Since the tensor algebra resolution computes the original action kernel and the coefficients of every kernel tensor lie in $M'$, the diagonal action there is injective. For the preceding two letter lengths see the [shorter argument](../marked22/a4.md).

Run `bash replay.sh | cmp - replay.log` with Python 3.11 or later and a C++17 compiler to reproduce the [individual rank checks](replay.log).
