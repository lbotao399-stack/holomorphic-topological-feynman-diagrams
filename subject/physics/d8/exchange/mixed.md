# Primary open–closed cancellation at a D8 wall

Use the [linear disks](disk.md), [regulated normal
propagators](normal.md), and [trace metric](../roots/README.md)
on a flat $U(N)$ stack. Assume the rank is the jump of the
top polyvector in the background, so the two fluxes satisfy
$n_{\rm R}=n_{\rm L}+N$. Here $N\ge1$. The closed inputs are
divergence-free primaries, meaning $\partial_\Omega\alpha_0=0$
for the holomorphic divergence. Work in the local limit at
zero tangential topological momentum.

For the primary contacts below, **the mixed equations alone**
fix the entire effective open quintic among all invariant
polynomials. With $q$ the field per flux unit and $d_k$ the
linear disk coefficients of polyvector degree $k$, its coefficient
polynomial is
$$
 \boxed{\frac{q d_4}{2\cdot5!}
 \left((n_{\rm L}+n_{\rm R})\operatorname{tr}X^5
 -5\sigma_1\operatorname{tr}X\,\operatorname{tr}X^4
 +10\sigma_2\operatorname{tr}X^2\,\operatorname{tr}X^3\right).} \tag{1}
$$
Thus the level in the [wall vertex](quintic.md) is
$\nu_*=(n_{\rm L}+n_{\rm R})/2$ also at symmetric heat
$\sigma_1=\sigma_2=0$, and also for a single brane. These
cases could not be fixed by the purely open eight-field test.
At $n_{\rm L}=0$, $\sigma_1=\sigma_2=1$ this gives the
[Ramond–Ramond polynomial](../roots/phase.md) with the sign
of the chosen orientation.

We use the two-scalar and scalar–polyvector conditions
$d_0^2=gq$, $d_k=d_0(g/d_0)^k$, $g d_0\ne0$, with $g/6$ the
closed cubic coefficient. With (1) the following contributions
sum to classical boundaries at the same relative order $\hbar^2$.

| External primaries | Closed side of the wall equation | Open side |
|---:|---|---|
| 2 | One marked disk end or the rank jump | Two linear disks sewn on an open field |
| 1 | Two disk ends including the rank terms | One linear disk sewn to (1) |
| 0 | Three disk ends including the rank terms | Quintic half-bracket and bare two-loop graphs |

Each marked term includes the sum over its allowed markings.
A rank term uses the background variation where appropriate.
The string power in the exponential is one in all three rows.
Each nonempty disk has one closed leg and power zero. The bulk
cubic has power one. On the open side each open contraction
supplies one power and each wall vertex in the table has power
zero. The [open graph normalization](README.md#order-and-slot-count)
is relative to the classical power $-1$.

## Endpoints of the closed cubic

Use the disk currents $\Phi_r$ of [the linear calculation](disk.md#linear-disk).
Set $\sigma_4=-\sigma_1$, $\sigma_3=-\sigma_2$. Include the
ordinary disk responses in the boundary values of the background,
denoted by $b_{\rm R},b_{\rm L}$ here. The ordered odd polyvector
generators are $\eta_1,\ldots,\eta_4$. The endpoints are
$$
\begin{aligned}
 b_{\rm R}&=q n_{\rm R}\eta_1\eta_2\eta_3\eta_4+
 \sum_{\substack{1\le r\le4\\\mathrm{disk\ arities}}}
 \frac{1+\sigma_r}{2}\,d_{r-1}\Phi_r,\\
 b_{\rm L}&=q n_{\rm L}\eta_1\eta_2\eta_3\eta_4+
 \sum_{\substack{1\le r\le4\\\mathrm{disk\ arities}}}
 \frac{-1+\sigma_r}{2}\,d_{r-1}\Phi_r .
\end{aligned}
$$
With $\operatorname{Tr}_X$ denoting top polyvector extraction and
wall integration, all three closed rows are the respective
coefficients of
$$
 \frac g6\operatorname{Tr}_X\left(
    (\alpha_0+b_{\rm R})^3-(\alpha_0+b_{\rm L})^3\right).        \tag{2}
$$
Indeed on the normal heat measure, the cumulative variable
$z=F_\epsilon(y)-1/2$ runs from $-1/2$ to $1/2$. A disk
contributes $z+\sigma_r/2$, and marking it differentiates that
factor. The free variation differentiates the rank background.
Thus the sum is a total derivative in $z$ including the jump.
A smooth external factor can be evaluated at $y=0$ by
concentration. A term containing $dy$ in that input or a
tangential propagator component vanishes against the marked
$dy$. The sign is positive by the [Berezin
calculation](normal.md#operator-order). These are the two
endpoints of the short-distance integration, without assigning
a value to a discontinuous field at zero.

Expanding (2) about the arithmetic mean gives
$$
 \frac g2\operatorname{Tr}_X\left[
 (b_{\rm R}-b_{\rm L})
 \left(\alpha_0+\frac{b_{\rm R}+b_{\rm L}}2\right)^2\right]
 +\frac g{24}\operatorname{Tr}_X (b_{\rm R}-b_{\rm L})^3.       \tag{3}
$$
The first term is a square of open variations modulo a classical
boundary. The last term contains no external closed input and
is precisely the opposite of the [bare open class](README.md#cancellation-on-the-wall)
at symmetric heat. In the disk calibration $q d_4=\pm1/(16\pi^4)$
its three-source coefficient after the symmetry factors is
$(q d_4)^2/4=1/(1024\pi^8)$.

## The square of wall variations

On a diagonal ghost let $c_i$ denote the entry of colour $i$.
Use the product expression for $\Phi_r$ and
$d_{r-1}=q(g/d_0)^r$. Then
$$
 b_{\rm R}-b_{\rm L}
 =q\sum_{\substack{1\le i\le N\\\mathrm{colours}}}
 \prod_{\ell=1}^4
 \left(\eta_\ell-\frac{g}{d_0}\partial_\ell c_i\right).
$$
Top extraction against one such product substitutes
$\eta_\ell=(g/d_0)\partial_\ell c_i$. As $gq=d_0^2$, the
first term of (3) becomes half the sum over colours of squares of
$$
 \left.
 d_0\left(\alpha_0+\frac{b_{\rm R}+b_{\rm L}}2\right)
 \right|_{\eta_\ell=(g/d_0)\partial_\ell c_i}.                  \tag{4}
$$
The $\alpha_0$ term is the Euler derivative of the linear disk.
For degree $k$, integrating a varied derivative by parts gives
the same result as varying the leading $c$. The other terms
vanish by divergence of the closed field or symmetry of second
derivatives. Cyclicity and the skew sign supply the same sign
for all $k+1$ positions, cancelling $1/(k+1)$. This also works for
matrix entries before taking the diagonal. On the diagonal the
gradient has no off-diagonal entries.

For the remaining part, a term with $r$ derivatives on the colour
$j$ and $4-r$ on $i$ contributes
$$
 \frac{q d_4}{2}
 \frac{(-1)^r\sigma_r}{r!(4-r)!}
 \varepsilon^{\alpha\beta\gamma\delta}
 \big((\partial c_j)^r(\partial c_i)^{4-r}\big)_{\alpha\beta\gamma\delta}.
$$
The four slots in parentheses are first derivatives in displayed
order. Sum these terms over all colours $j$ and $r=1,\ldots,4$.
The rank term contributes
$q d_4(n_{\rm L}+n_{\rm R})/2$ times the four ordered derivatives
of $c_i$. Thus, stripping $q d_4/2$ and the volume divided by
$4!$, the polynomial for the polarized quartic at eigenvalue
$x_i$ is
$$
 (n_{\rm L}+n_{\rm R})x_i^4+
 \sum_{\substack{1\le j\le N\\\mathrm{colours}}}
 \left(-4\sigma_1 x_i^3x_j+6\sigma_2 x_i^2x_j^2
              +4\sigma_2 x_i x_j^3-\sigma_1 x_j^4\right).
$$
This is one fifth the derivative of the polynomial in parentheses
in (1). Hence (4) is exactly the total open Euler derivative on
these inputs. The open contraction supplies the negative of the
first term of (3).

For example at polyvector degree two an external $\mu$ selects
the following term in (2):
$$
 \frac{d_2 q d_4}{2}\operatorname{Tr}_X\left[
 \mu\left((\sigma_2-\sigma_1)\Phi_2\Phi_4-\sigma_2\Phi_3^2\right)
 \right].
$$
Here $r+s=6$. The coefficient is $(\sigma_r+\sigma_s)/2$ for
each ordered pair, by the endpoint difference. The [two
six-wave measurements](poisson.md#two-explicit-closed-channel-measurements)
distinguish these two terms.

## Explicit matrix primitives

The two mixed rows above admit polynomial corrections on all
matrix inputs. In a trace of first jets of the odd ghost the
[classical differential](../roots/README.md#an-explicit-primitive-at-arbitrary-rank)
kills every adjoint action after summing over the slots.
On a second derivative it leaves
$$
 \partial_i\partial_j c\ \longmapsto\
 -\partial_i c\,\partial_j c-\partial_j c\,\partial_i c .
$$
Thus one can sort each trace into a strictly increasing exterior
word modulo classical boundaries. For an out-of-order pair
with $l$ preceding odd factors, replace the unsorted pair by
minus its exchange and record the second derivative with factor
$(-1)^{l+1}$. For identical adjacent indices record half that
coefficient and discard the sorted remainder. Include the
parity of the external coefficients in $l$.

For the two-input equation the open trace is the concatenation
of two alternating matrix words. The closed side has their
full antisymmetrization, or zero above degree four. For the
one-input equation the open side pairs the alternating word of
the closed input with the polarized matrix gradient in (1).
The [calculation](mixed.py) forms the other side directly by
multiplying the disk currents and extracting top degree. In all
cases the ordered remainders cancel using only trace cyclicity,
graded exchange of traces and the sorting step. Differentiating
each resulting primitive reproduces the open magnitude minus
the closed term as densities, with no further integration by parts.
The no-input row already has the [seven explicit
corrections](wall.json) including the four open theta shapes.

For two separately labelled copies of
$\partial_1\wedge\partial_2$ the exterior product is zero.
After division by $d_2^2$ the required correction has differential
$$
 \begin{aligned}
 \delta_{\rm CE}\left[-\frac14
   \operatorname{tr}\big((\partial_1^2c)(\partial_2 c)^2\big)\right]
 &=\frac12\operatorname{tr}\big((\partial_1 c)^2(\partial_2c)^2\big)\\
 &=\frac14\operatorname{tr}\left[
  \big(\partial_1c\,\partial_2c-\partial_2c\,\partial_1c\big)^2\right].
 \end{aligned}
$$
The last equality uses graded cyclicity. On the matrices
$E_{12},E_{21},E_{12},E_{21}$, the matrix units of a two-dimensional
block, with momenta $e^1,-e^1,e^2,-e^2$ in the dual coordinate
basis, the polarized answer is
$\operatorname{tr}((E_{11}-E_{22})^2)/2=1$.

## Necessity of the mean and uniqueness

Hold the linear disks and endpoint data fixed. A difference
between two possible quintics must have zero mixed tree class
against a nonzero constant closed bivector. The [Poisson
test](poisson.md#the-six-field-test) forces that difference
to be a multiple of $\operatorname{tr}X^5$ at any rank.

For a scalar primary use a holomorphic wave of momentum
$-e^1-e^2-e^3-e^4$, and on any one colour four open waves
of momenta $e^1,e^2,e^3,e^4$. The scalar has zero divergence
without being constant. In units $q d_4 d_0/2$, (2) minus
the open magnitude is
$$
 n_{\rm L}+n_{\rm R}-2\nu_* .
$$
Indeed the two $\sigma$ contributions agree separately. The
four derivatives on the chosen colour fill the volume once.
The open classical differential vanishes on these commuting
waves. Use freely closed tangential inputs independent of the
normal direction, with the tangential form degree distributed
to give the wall volume. In local holomorphic symbols the
free variation of a regular mixed correction vanishes as well.
This proves the claimed necessity, including at $N=1$.

For several commuting stacks, interchanging a pair of ordered
colours changes the indicated phase lift by a multiple of
$(x_i-x_j)^5$. The same scalar test of the difference vanishes:
the sum of the two partial derivatives is zero. Together with
the [bivector calculation](poisson.md#other-even-dimensions-and-separated-colour-groups)
this explains why neither probe fixes this ordering ambiguity
for separate gauge groups.

These calculations concern the primary contact equations with
the stated sources. They do not derive the flux identification
from untwisted fields or rule out new sources if the central
gauge mode is removed. Descendant couplings, the full quantum
closed theory and a supersymmetric wall action are outside the
calculation.

## Replay

[Matrix log](mixed.log) and [wave log](poisson.log).
For two inputs there are $16^2=256$ ordered exterior components,
117 with nonzero difference before the correction. For one input
all 16 components are tested separately for $2n_{\rm L}$, the
rank term and both homogeneous additions. The arity-zero trace
is retained as $N$.

~~~sh
python3 -B mixed.py | cmp - mixed.log
python3 -B poisson.py | cmp - poisson.log
python3 -B primitive_wall.py | cmp - primitive_wall.log
~~~
