# A finite planar weight bound in every fixed degree

Write $\mathfrak h_+$ for the Lie algebra of Hamiltonians in two variables of polynomial degrees at least three, with Poisson bracket. Use weight $m-2$ on degree $m$. In each fixed weight the chain spaces are finite. For $h\ge2$,
$$
 \boxed{\quad w+2h\ge3h\,e^{4(h-1)}
           \ \Longrightarrow\ H^h(\mathfrak h_+)_{w}=0.\quad}    \tag{1}
$$
The same bound holds for degree $h$ on the full formal Hamiltonian fields, both relative to the quadratic $\mathfrak{sl}_2$ and absolute. In particular only finitely many weights can contribute in any one degree. The bound is coarse, leaving a gap to the [computed planar ranks](../planar-chains.md).

For a global supported obstruction at $T=2k-3$, a chart test at fixed positive normal index $R$ has plane weight $2(T-R)$ and degree at most $6+2R$ by [the normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight). Thus every such test is zero whenever
$$
                   2T+12+2R\ge3(6+2R)e^{4(5+2R)} .              \tag{2}
$$
This includes spectral torsion at that index. For instance at $R=1$ it requires $k\ge6e^{28}-2$. The conclusion allows the first nonzero index to grow with perturbative order.

## The chain Laplacian

Identify the degree-$m$ Hamiltonians with the space $V_m$ of binary forms of degree $m$ by sending $f\in V_m$ to the Hamiltonian $f/m$. Give $V_m$ the Hermitian inner product in which the monomials $x^{m-i}y^i$ are orthogonal of square norm $1/\binom mi$. This auxiliary inner product is $SU(2)$ invariant and does not change the Lie bracket on Hamiltonians. In these coordinates the bracket map $B_{ab}:V_a\otimes V_b\to V_{a+b-2}$ is
$$
                  B_{ab}(f,g)=\frac{a+b-2}{ab}(f_xg_y-f_yg_x).
$$
Give exterior powers the induced determinant inner product. Write $\partial$ for the chain boundary with $\partial(u\wedge v)=[u,v]$ and $\partial^*$ for its adjoint. On a monomial of wedge degree $h$, the Laplacian $\partial\partial^*+\partial^*\partial$ is the sum of the following terms.

* A scalar $\mu_m$ for each occupied degree $m$.
* A self-adjoint pair operator for each pair, preserving the sum $L$ of the two polynomial degrees.

Indeed $\partial^*$ is the degree-one exterior derivation replacing a letter by its bracket adjoint. Composing both ways, terms on disjoint slots cancel. Splitting and rejoining one letter gives
$$
 \mu_m=\frac12\sum_{a=3}^{m-1}\frac{m^2(m+2)}{a(m+2-a)}
                   =m^2\sum_{a=3}^{m-1}\frac1a .                  \tag{3}
$$
To check the norm, for real two-vectors $u,X,Y$ put $uX=u_1X_1+u_2X_2$ and $[X,Y]=X_1Y_2-X_2Y_1$. The bracket adjoint on the power $(uX)^m$ in the summand $a+b=m+2$ is
$$
           m[X,Y] (uX)^{a-1}(uY)^{b-1}.
$$
This follows by pairing against powers in both variables. Composing with $B_{ab}$ gives the scalar $m^2(1/a+1/b)$. Passage from ordered pairs to the exterior square contributes $1/2$.

For the pair operator use the isometry $u\wedge v\mapsto(u\otimes v-v\otimes u)/\sqrt2$. The join followed by a split acts as $B^*B/2$, with $B$ the bracket on the sum of ordered pairs. For the other terms split the first slot by $B_{q,p}^*$ and fuse its degree-$q$ factor against the second slot by $B_{q,j}$, leaving the degree-$p$ slot first. Also include the term interchanging both input and output positions. These terms have a plus sign: in $\partial(a\wedge b\wedge v)$ the cross term $-[a,v]\wedge b$ equals $b\wedge[a,v]$, and the other cross term is identical after antisymmetrizing the split. This verifies the pair decomposition in exterior degree two. On further slots the identical calculation applies with the exterior permutation signs. Equivalently one takes the sum of these operators on tensor positions restricted to alternating tensors.

## The pair matrices

Fix $L$. A pair of degrees $m,j=L-m$ contains one copy of $V_{L-2s}$ for each $0\le s\le\min(m,j)$. In variables $X,Y$ a highest vector is
$$
         H_{m,j,s}=[X,Y]^s X_1^{m-s}Y_1^{j-s}.
$$
This is the binary-form tensor product decomposition, also obtained by counting these highest vectors and their dimensions. The squared norm is
$$
 N_{m,j,s}=\sum_{i=0}^s \frac{\binom si^2}{\binom mi\binom j{s-i}}
              =\frac{s!\,(L-s+1)_s}{(m)_s(j)_s},                 \tag{4}
$$
where $(t)_s=t!/(t-s)!$. The equality follows by the binomial convolution, writing the sum after multiplication by $(m)_s(j)_s/(s!)^2$ as
$\sum_i\binom{m-i}{s-i}\binom{j-s+i}{i}=\binom{L-s+1}s$.
Use the unit vectors $H_{m,j,s}/\sqrt{N_{m,j,s}}$. By equivariance it suffices to bound the matrices on these highest vectors. Their indices run from $\max(3,s)$ through $L-\max(3,s)$. If $v_m$ are the coefficients then
$$
                            v_{L-m}=(-1)^{s+1}v_m               \tag{5}
$$
by exterior antisymmetry.

For an output of degrees $p,k=L-p$ with $p<m$ put $t=m-p$, $q=t+2$, $C_s=s(L-s+1)$, and
$$
 A_{pm}=\left(\frac{(p)_s(j)_s}{(m)_s(k)_s}\right)^{1/2}.
$$
The split of the first input gives the following entry, the opposite split gives its transpose, and the diagonal is absent since $q\ge3$:
$$
            E_{pm}=\frac{mk}{t+2}\, A_{pm}
                      \left(1-\frac{(t+2)C_s}{p j}\right).       \tag{6}
$$
The other pair term $B^*B/2$ vanishes unless $s=1$, when it is the positive matrix
$$
                  \frac{L(L-2)^2}{2\sqrt{m j p k}}               \tag{7}
$$
including the diagonal. Indeed $B_{m,j}$ takes $H_{m,j,1}$ to $L(L-2)X_1^{L-2}/(m j)$.

For (6) apply the split and fusion to powers with real input vectors $u,v$. After removing $mk/q$ the kernel in the output variables $X,Y$ is
$$
 (uX)^p(vY)^j(uY)^t
    - q [X,Y][u,v] (uX)^{p-1}(vY)^{j-1}(uY)^t .
$$
This follows by differentiating the split formula in the variable fused with $(vY)^j$ and using the two-dimensional determinant identity. On $H_{m,j,s}$ the first term has coefficient $(p)_s/(m)_s$ at $H_{p,k,s}$ by polarization: all $s$ alternating pairs must use the first output for their first slot. The second term contracts one alternating derivative in the two inputs, divided by $m j$. This derivative takes $H_{m,j,s}$ to $C_s H_{m-1,j-1,s-1}$, as seen by differentiating the determinant power. Thus the second coefficient is $-q C_s (p-1)_{s-1}/(m j (m-1)_{s-1})$ when $s>0$. Restoring $mk/q$ and multiplying by $\sqrt{N_{p,k,s}/N_{m,j,s}}$ gives (6).

## A uniform lower bound for a pair

We prove that the pair operator is bounded below by $-2L^2$ times the identity. Continue symmetric kernels from $p\le m$ by transposition, using $t=|m-p|$. The kernels $1/(t+2)$ and $p j$ on the indicated half are positive semidefinite. The first is $\int_0^1 r\,r^t\,dr$, and $e^{-|x-y|}$ is positive semidefinite by its Fourier transform $2/(1+\xi^2)$. The second is $L\min(p,m)-pm$, the Gram kernel of centered interval indicators on $[0,L]$ multiplied by $L$. Products of these kernels are positive semidefinite by tensor product. We use the absolute row sum to bound the norm of a symmetric error matrix.

At $s=0$ use $mk=p j+tL$. The first term $p j/(t+2)$ is positive semidefinite before removing a diagonal of at most $L^2/8$. The remaining entries have absolute value at most $L$, so the bound follows.

At $s=1$ the first term is $\sqrt{m j p k}/(t+2)$, positive semidefinite with its diagonal. Include the diagonal in both terms of (6) for the moment. Removing the diagonal at the end costs at most $L^2/8$ since its value is $m j/2-L$. By (5) compress to symmetric coefficients under reflection about $L/2$. Put $a_m=\min(m,L-m)$. Averaging $mk$ in the symmetric extension over reflection in the column gives $L(L-\min(a_m,a_p))/2$. Hence (7) plus the second term of (6) on this subspace is
$$
              \frac{L^2}{2\sqrt{m j p k}}
                    \big(\min(a_m,a_p)-4+4/L\big).
$$
The kernel $\min(a_m,a_p)-3$ is positive semidefinite by interval indicators. The remaining negative rank-one term has norm at most
$$
                  \frac{L^2}{2}\sum_{m=3}^{L-3}\frac1{m(L-m)}
                    =L\sum_{m=3}^{L-3}\frac1m\le L^2/3 .
$$

For $s\ge2$ put $A'_{pm}=A_{pm}mk/(p j)$ on $p\le m$. This kernel is positive semidefinite: it equals $e^{-|g(p)-g(m)|}$ for
$$
             g(p)=\frac12\log\left(
                \frac{(p)_s/p^2}{(L-p)_s/(L-p)^2}\right),
$$
an increasing function since $(p)_s/p^2$ increases on $p\ge s$. Now (6) is
$$
                  \frac{p j}{t+2} A'_{pm}-C_s A'_{pm}
                                   \qquad(p<m).
$$
The first term is positive semidefinite with its diagonal, again costing at most $L^2/8$ upon deletion.

For $s=2$ one has $2/3\le A'_{pm}\le1$, by substituting the two factors and using $p,j\ge3$. The all-ones matrix annihilates (5) in this case. Subtracting it from the full $A'$ leaves norm at most $L/3$. Since $C_s\le2L$ and deleting the negative diagonal improves the bound, this suffices.

For $s\ge3$ the falling factorials in $A'$ yield
$$
      A'_{pm}\le\left(\frac{p j}{mk}\right)^{(s-2)/2}
                \le \left(\frac{L-t}{L+t}\right)^{s-2} .
$$
The last ratio bound follows by maximizing $p j$ at $p=j=(L-t)/2$. Bound the two sides of any row by the integrals of this decreasing function from zero to their respective lengths. Their sum is at most
$$
               2L\int_0^{1/2}\left(\frac{1-x}{1+x}\right)^{s-2}dx
$$
by concavity of its primitive. At $s=3$ this is $L(4\log(3/2)-1)<5L/8$ by the alternating logarithm through degree nine. At $s\ge4$ use $e^{-2(s-2)x}$ in the integral, giving $L(1-e^{-(s-2)})/(s-2)$. Multiplication by $C_s\le sL$ bounds the negative off-diagonal norm by $15L^2/8$: for $s=4$ use $2(1-e^{-2})<15/8$ and for $s\ge5$ use $s/(s-2)\le5/3$. Including the diagonal cost proves the pair bound in all cases.

## Vanishing

On degree $h$ and weight $w$ write $D=w+2h=\sum_i m_i$ for the total polynomial degree. The operator bound on each pair, summed over positions, gives the diagonal lower bound
$$
 \sum_i m_i^2\log(m_i/3)-2\sum_{i<j}(m_i+m_j)^2
 \ \ge\
 \left(\log\frac{D}{3h}-4(h-1)\right)\sum_i m_i^2 .
$$
Indeed (3) dominates the integral of $1/x$ from three to $m_i$, strictly at $m_i>3$. With weights $m_i/D$, the covariance of $m_i$ and $\log m_i$ is nonnegative. Jensen's inequality on $x\log x$ gives $\sum m_i\log m_i/D\ge\log(D/h)$. Finally $(m_i+m_j)^2\le2(m_i^2+m_j^2)$. Thus the Laplacian is strictly positive under (1), proving vanishing by finite-dimensional Hodge decomposition.

For relative cochains of degree $n$ on the full plane filter by the number $a=0,1,2$ of translation slots. A bracket with a translation differentiates a positive Hamiltonian, discarding quadratics, and two translations commute. The preserving differential is the positive bracket. Its cohomology is taken in degree $h=n-a$, weight $w+a$, followed by tensoring with the translation exterior coefficients and taking linear invariants. Under $w+2n\ge3n e^{4(n-1)}$ one has $w+a+2h\ge3h e^{4(h-1)}$ for $h\ge2$. At $h=1$ only cubics survive since each higher degree is the bracket image of a cubic with the preceding degree. At $h=0$ only constants survive. Their weights are excluded. This proves the relative assertion, and taking the linear Lie algebra cohomology first gives the absolute one, with relative degrees $n,n-3$. The threshold $3n e^{4(n-1)}-2n$ is increasing for $n\ge1$, giving (2).

The [rational checks](planar-ceiling.py) compare the exterior Laplacian with the pair formula on 324 words and compute all 1,876 lowering transitions through total pair degree eighteen directly on monomials. Compare the output with [the transcript](planar-ceiling.log).
