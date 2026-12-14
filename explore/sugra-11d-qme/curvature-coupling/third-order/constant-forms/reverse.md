# Determination by one intermediate form count

Fix a nonzero coupling $g$. For closed ten-input integrated cochains
in the [constant insertion theorem](README.md), each of the three
maps $C\mapsto C_3$, $C\mapsto C_5$, $C\mapsto C_7$ is injective.
Here $C_w$ takes $w$ closed two-forms and $10-w$ divergence-free
vectors. To see the full implication, write the two chains of
determinations side by side,
$$
 \begin{aligned}
 C_3&\Rightarrow C_5\Rightarrow C_7\Rightarrow C_9,\\
 C_7&\Rightarrow C_5\Rightarrow C_3\Rightarrow C_1 .
 \end{aligned}
$$
The first row follows from the [forward equations](README.md#reduction-to-finite-dimensional-tests).
This note proves the second. Starting at any intermediate count
reaches every other count. The physical two-loop graph and the bracket
with the [normalized curvature primitive](ward.md) both satisfy these
hypotheses. The result concerns actual integrated symbols on strict
inputs. It does not replace these symbols by individual cohomology
pairings.

## Reverse equations

Apply the constant insertion identity at $w+1$ form inputs and suppose
$C_{w+2}=0$. The surviving terms replace one of these forms by
$g(f\wedge F_i)^\sharp$, with $f$ an arbitrary constant two-form.
Fix the other $9-w$ vector inputs. At a momentum $p_i$ write
$W_i=\ker p_i$. A form wave $p_i\wedge\alpha_i$ has
$\alpha_i\in W_i^*$, and the output of $C_w$ on replacing position
$i$ by a vector is a covector $b_i$ on $W_i$, multilinear in the
other form polarizations. Testing all $f$ gives
$$
 \sum_{i=0}^{m-1} p_i\wedge b_i(\alpha_{j\ne i})\wedge\alpha_i=0,
 \qquad m=w+1 . \tag{1}
$$
Overall and position signs can be absorbed into $b_i$. Both covectors
at position $i$ are read modulo $p_i$. As in the forward proof, one
may work on generic balanced momenta. Rescaling any of the $p_i$ in
this linear system merely changes the scale of an unknown. The
coordinate changes below act on the tensor equation and need no
equivariance hypothesis on the cochain.

Normalize up to five momenta to coordinate covectors. In the
six-position calculation use $p_0,\ldots,p_4=e^0,\ldots,e^4$ and
$p_5=-\sum_{j=0}^4 e^j$. Six generic covectors admit this normalization
up to rescaling, by expressing the last in the first five and absorbing
its nonzero coordinates. In positions $i<5$ take covectors $e^j$ with
$j\ne i$, and in position 5 take $e^1,\ldots,e^4$.
The [integer elimination](reverse.py) uses unit pivots throughout the
following three systems.

| Positions | Columns | Rank | Dimension visible in the last response |
|---:|---:|---:|---:|
| 2 | 32 | 32 | 0 |
| 4 | 1024 | 1022 | 2 |
| 6 | 24576 | 24083 | 333 |

For the last column here, retain the coefficients of the last position
in each column dependence. A dependence originating earlier has no
component there. A dependence originating in the last position has
its new last-position coordinate with coefficient one. These retained
rows give an integral basis for the possible last responses over the
rationals.

The first row proves the $w=1$ claim. For $w=3$ take the three form
positions at $e^0,e^1,e^2$. Choose two of the remaining vector waves
at $e^3,e^4$ with polarizations
$(3,13,3,0,7)$ and $(8,5,11,8,0)$. In each of the two resulting
four-position systems evaluate the last response on the specified
vector. For the second system interchange axes 3 and 4. The combined
four rows in dimension $4^3=64$ have rank four. The common evaluation
therefore vanishes. This holds generically by the same full-rank
minor, and the remaining five vector momenta can supply balance.

## Five forms

First fix five form positions with independent momenta, using them as
the covector basis. There are $4^5=1024$ covector test words. Of these,
44 have all five covector labels distinct, since each position omits its
own axis. We first show the tensor is supported on these 44 entries.

Choose three of the five vector positions, and write the momentum
of each chosen vector as
$$
 -\sum_{j=0}^4 d_j^{-1} e^j .
$$
The three rows $d$ used for the certificate are listed in
[reverse.json](reverse.json). The other two vector momenta are free
apart from conservation. For each row take the six-position test
with this vector in the last position. In the normalized frame
vectors transform by $\operatorname{diag}(d_j^{-1})$ and covectors
by $\operatorname{diag}(d_j)$. Thus a word with labels $l_i$ acquires
the multiplier $\prod_i d_{l_i}$ up to a common nonzero scale. The
normalized last vector has coordinate sum zero. Choose its last
four coordinates to be any cyclic shift of the corresponding row
listed in the receipt. The three sets of four vectors are bases
with determinants $-18096,3003,-6864$.

For each of these twelve choices, evaluate the 333 last responses
and keep the 980 entries having a repeated label. The resulting
matrices have rank 295 **over the rationals**, checked by integer
elimination before the diagonal scaling. This rank is unchanged for
every nonzero diagonal scaling while holding the normalized vector
fixed. For each of the $4^3$ choices of three basis vectors let
$A,B,C$ be the three matrices including their scalings. The replay
checks modulo $104729$ that the first two row spaces have sum of
dimension 570 and intersection of dimension 20. This intersection
together with the third space spans dimension 315. Indeed, to form
the intersection one uses all linear combinations matching a row
of $A$ to a row of $B$, by computing the nullspace of the transpose
of their stack. These dimensions imply
$$
 \operatorname{rank}
 \begin{pmatrix}
 A&A\\ B&0\\0&C
 \end{pmatrix}=885 .
$$
For clarity, the sum dimension and the intersection dimension imply
that the first two ranks sum to 590. Each single rank is at most 295
by the rational bound. The last sum dimension then forces the third
rank to be 295 with zero triple intersection.

The rank 885 lower bound lifts by a minor and holds on a dense open
set of the three momentum rows. The fixed rational upper bounds of
295 per block now force the triple intersection to vanish there.
The normalized bases remain bases for all those momenta. By
multilinearity in the three chosen vector slots the 980 entries
vanish for **all** vector polarizations. This step uses the fixed
bases and the characteristic-zero upper bounds to control any
change of kernel dimension. In particular it does not assume a
modular image-intersection dimension bounds the rational one.

## Compatibility of the remaining entries

Return to (1) with six generic positions. For each choice of
distinguished vector position $i$ the other five form positions
have the sparsity just proved in **their own momentum basis**.
Use the six normalized covectors satisfying $\sum_i p_i=0$.
For $h\ne i$, write a potential as $\sum_j a_{h,j} p_j$.
Set $a_{h,h}=0$, also $a_{h,5}=0$ if $h\ne5$ or
$a_{5,0}=0$ if $h=5$. In the frame omitting position $i$
the coefficient in direction $p_j$, $j\ne i,h$, is
$a_{h,j}-a_{h,i}$. The local component along $p_h$ drops out.
Consequently each surviving five-form entry expands as a product
of five such differences.

There are now just $6\cdot4\cdot44=1056$ columns in (1). The replay
expands these differences, wedges with the two covectors at the
distinguished position and its momentum as in (1), and obtains rank
1056 modulo the same prime. This proves the final zero on a dense
open set. Detection by conserving waves extends the vanishing to
the complete integrated symbol. Subtracting two solutions gives
the three determination statements.

~~~sh
python3 -B reverse.py | cmp - reverse.json
~~~
