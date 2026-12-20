# Transpose before summing the sites

The [matrix pairing](matrix.md) also gives a check on each
individual Dunkl momentum before colour projection. Let
$N=mj$, $\epsilon_2=j\epsilon_1\ne0$. On the ordered cover
write $\eta$ for an assignment of the labelled slots
$1,\ldots,N$ to the centres $1,\ldots,m$, with each centre
used $j$ times. Let $f_\eta$ be the restriction of a polynomial
on the original cluster arrangement to that assignment.
Write $\partial_i=\partial/\partial u_i$ and
$a_i=\partial_i\log\Delta$ for the Vandermonde in [the pairing](matrix.md).

For slot $s$ at centre $i=\eta(s)$ the restriction of
[(2)](fusion.md) is
$$
 \frac{(y_s f)_\eta}{\epsilon_1}
  =(\partial_i-j a_i)f_\eta
   +\sum_{\substack{\eta(t)\ne i\\\mathrm{slots}}}
      \frac{f_{\eta\circ(st)}}{u_i-u_{\eta(t)}}.                    \tag{1}
$$
The internal block gives the tangent derivative. Each other
block contributes $j$ diagonal terms and its $j$ possible swaps.

On the matrix side take a variable endomorphism $Z$ of
$\mathbb C^m$. Use polynomial tensors $g$ with $N$ vector
slots obeying
$$
        g(hZh^{-1})=(\det h)^{-j}h^{\otimes N}g(Z)
                        \quad(h\in GL_m).
$$
For diagonal $Z$ with entries $u_i$, diagonal $h$ forces
precisely the balanced assignments above. Permuting the
eigenvalues gives the sign to power $j$. Put $X_s=Z$ on
slot $s$. Use the endomorphism of derivatives
$\partial/\partial Z^b{}_a$ in row $a$, column $b$ there,
writing the resulting operator as $D_s$. In abstract slots it acts by
$$
 (D_sg)^{a_1\ldots a_s\ldots a_N}
       =\frac{\partial}{\partial Z^b{}_{a_s}}\,
                    g^{a_1\ldots b\ldots a_N}.
$$
For $k\ne i$, differentiate the covariance in the direction
of the elementary matrix in row $k$, column $i$. Its commutator
with diagonal $Z$ is $u_i-u_k$ times that matrix. Thus
$\partial g/\partial Z^k{}_i$ is the total action of this
elementary matrix divided by $u_i-u_k$. The term acting
in slot $s$ gives the diagonal correction. Each other term
swaps its slot with $s$. It follows that
$$
 (D_sg)_\eta=(\partial_i+a_i)g_\eta+
      \sum_{\substack{\eta(t)\ne i\\\mathrm{slots}}}
               \frac{g_{\eta\circ(st)}}{u_i-u_{\eta(t)}}.          \tag{2}
$$

The swap matrix is skew under the assignment pairing since
the denominator changes sign. In the density $\Delta^{1-j}$
the derivative transposes to $-\partial_i-(1-j)a_i$.
Consequently
$$
                    x_s^{\mathsf t}=X_s,\qquad
                    y_s^{\mathsf t}=-\epsilon_1 D_s .
$$
In particular the mixed commutator of $D_s$ with $X_t$ for
$t\ne s$ is the slot permutation $(st)$. The same-slot
commutator is
$$
 [D_s,X_s]=j-\sum_{\substack{t\ne s\\\mathrm{slots}}}(st).
$$
Directly in (2) the derivative gives one, the swaps to different
centres give minus their permutations and the $j-1$ omitted
internal permutations act identically. The same formulas
follow by transposing the original Cherednik relations.

To see the pairing at all collisions take $K=N$ and the
multilinear colour weight in [the spin pairing](matrix.md).
Each of $N$ distinct colours occurs once, identifying a monomial
in the site colours with an assignment. On the first side,
symmetrizing an original polynomial with these distinct colours
gives its restrictions, up to a fixed nonzero factor. On the
second, contracting each slot of a covariant with the corresponding
colour row gives exactly the multilinear determinant
semi-invariants. Indeed contracting against arbitrary rows
is an isomorphism between multilinear functions and tensors,
and transforms the determinant covariance into the matrix-model
condition. On the diagonal the sitewise contraction pairs
equal assignments with a common multiplicity. Thus the
perfect pairing descends to this weight and explains
the agreement of the two formal transposes.
