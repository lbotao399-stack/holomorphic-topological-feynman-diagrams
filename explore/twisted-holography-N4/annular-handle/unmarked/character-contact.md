# A first-order contact invisible to the full single-graviton character

Let $\mathcal A$ denote the [polynomial character algebra](handle-descent.md)
on the full set of jets, with simultaneous color transpose fixed.
We ask whether $Q_1$ on ordinary products of its generators lands
back in $\mathcal A$. This is a different requirement from finding
a closed lift with prescribed initial representative. It would
allow a nonzero one-loop differential on the source.

For the first failure, count the total input tangent derivatives,
including those in $dC$. At nonzero $g$ the answer is sharp.

| Matrix rank | Least total tangent derivatives in an input product with $Q_1$ outside $\mathcal A$ |
|---|---:|
| $N=1$ | none |
| $N=2$ | 1 |
| $N\ge3$ | 0 |

In both finite cases two length-two single gravitons suffice.
These statements hold for the centered character as well. At
every $N\ge2$ a **single fixed value** of the character permits
arbitrarily many independent one-loop contact coefficients.
Consequently even finitely many extra scalar cochains cannot
restore this closure for all jets. We give the implication for
a corrected substitution below.

## A common character with arbitrary two-variable response

Use $t_1,t_2,t_3$ equal to the Pauli matrices divided by two
in one block. Write $\tau=1/2$ for the trace normalization.
Use tangent coordinates $x,y$ dual to the physical derivatives
$\partial_{+\dot+},\partial_{+\dot-}$, respectively. The
corresponding displacements in the fan are rescaled by the
same convention. Put $b'=b/(\mathrm i g)$ in the
[superfield](../../../../sources/LLC_main.tex#L4772).
Choose independent odd constants $\xi,\eta,\zeta$. Take
any formal series $f(x,y)$ with $f(0,0)=0$, and set
$$
 \begin{aligned}
  a&=\sqrt{1-f^2},\qquad a(0,0)=1,\\
  A&=a t_1+f t_2,\qquad D=-f t_1+a t_2,\qquad B=t_3,\\
  C&=\mathrm i g(x\xi+y\eta)B+\theta_1 A-\theta_1\theta_2\zeta D .
 \end{aligned}                                                   \tag{1}
$$
These are evaluations of the cochains on the field algebra,
with no field equation imposed.

Every coefficient of $\operatorname{Tr}\exp(dC)$ is independent of
$f$, at all tangent points and all odd parameters. To see this,
use the scalar product $\operatorname{Tr}(UV)/\tau$ in the
two-color block. The components of $dC$ along the three mutually
orthonormal directions $A,D,B$ come from
$$
 dC=d\theta_1 A+(\theta_1 d\theta_2-\theta_2 d\theta_1)\zeta D
      +\mathrm i g(dx\,\xi+dy\,\eta)B
      +\sum_{j=x,y} dj\,(\theta_1\partial_j A-
                                 \theta_1\theta_2\zeta\partial_j D).
$$
The last sum squares to zero by $\theta_1^2=0$. Its only possible
cross terms in the trace of the square contain the derivative
of $A\cdot A$ or of $A\cdot D$. Both vanish, including the sign
from moving the odd factors into the displayed order. All other
pairings are constant. The matrix $dC$ is even and traceless in
this block, so the trace of its square fixes the traces of all
powers by the two-dimensional characteristic identity. Padding
the block only adds a constant to the exponential trace.

Use the two length-two coefficients
$$
 \begin{aligned}
       G&=\operatorname{Tr}((\gamma^1)^2),\\
       H&=[\theta_2\theta_3]\operatorname{Tr}
                 ((\partial_{\theta_1}C)(\partial_{\theta_2}C))
        =\operatorname{Tr}(\beta_1\beta_3+\gamma^2 b').
 \end{aligned}
$$
Odd derivatives act on the left. Write $G(0)$ and $H(x,y)$
for the ordinary Taylor families of these operators at the
indicated displacements. On (1) the exact contact is
$$
         \boxed{\displaystyle
 Q_1\big(G(0)H(x,y)\big)=-\frac{g^2}{64\pi^2}\,\xi\eta\zeta f(x,y).}
                                                                 \tag{2}
$$
The operations act before substitution. Each factor is closed
separately, so we need the cross terms only. A derivative on the
second term of $H$ always leaves a vanishing spectator. Of the
other two choices only $\beta_1$ can contract with $\gamma^1$
by the common odd integration. This pair saturates that integral,
so the endpoints are both differentiated ghosts. They are
constant on (1), making the displaced triangle equal the
[coincident partner contact](../../../../sources/LLC_main.tex#L4070).
Equivalently every extra input Taylor derivative must go to
the surviving partner. The two choices in $G$ and the two
spin orders multiply the trace norms by $4\tau^2=1$.
The resulting color pairing of $A(0)$ with $D(x,y)$ is
$-f(x,y)$, since both are perpendicular to $B$ and
$C_{123}=1$. This proves (2) with $\epsilon^{+-}=1$.
Internal colors remain in the same block. In particular a
single input derivative suffices, by choosing $f=x$ and
reading the coefficient at the origin.

## The lower bound at two colors

Use the centered superfield first. Every generator with no
tangent derivatives is a polynomial in the coefficients of
the pairings $A_i\cdot A_j$ with $A_i=\partial_{\theta_i}C$.
This follows by applying the two-dimensional characteristic
identity to $\sum d\theta_i A_i$. A derivative-free linear
combination of general character products can be treated by
setting all positive tangent orders to zero.

To see closure of the first variation, represent the quadratic
generators by $\int d^3\theta\,F^{ij}(\theta) A_i\cdot A_j$
for symmetric coefficient tests $F^{ij}$. In the common odd
coordinate the variational derivative is, up to a fixed sign,
$2\sum_{i,j}(\partial_{\theta_i}F^{ij}) A_j$. Indeed integrating
by parts leaves no second derivative of $C$, since those
derivatives are antisymmetric in $i,j$. For each cross term
of the triangle use
$$
              \sum_R C_{ARD}C_{BRE}
                     =\delta_{AB}\delta_{DE}-\delta_{AE}\delta_{DB}.
$$
The answer contains only products of pairings among $A_i$ and
the two first tangent derivatives of $C$, all at the same
$\theta$. Those pairings are already the coefficients of
$\operatorname{Tr}(dC)^2$, including the antisymmetric tangent
pair. Extracting the odd coefficients therefore lands in
$\mathcal A$. A positive fan vanishes on any one single graviton.
The second-order rule now proves the assertion on all products.
The free center contributes only spectator factors because any
central spoke has zero bracket. At rank one all interactions
vanish. The [independent jet calculation](../../../../notes/reviews/2026-12-13-handle-jets.md)
also checks the two-axis triangle inversion and the moving pair.

## A constant pencil at three or more colors

In the first three colors put
$$
 A=\operatorname{diag}(-1,0,1),\qquad
 B_1=E_{13}+E_{31},\qquad
 B_2=E_{12}+E_{23}+(E_{21}+E_{32})/2 .
$$
Here $E_{ij}$ are matrix units. For either $B=B_1,B_2$ take
$C=(\theta_1+\theta_2)A+\mathrm i g(x\xi+y\eta)B$.
In both cases
$$
      \det(\lambda I-sA-tB)=\lambda(\lambda^2-s^2-t^2)
$$
on that block. This gives identical character data by
substituting the even coefficients of $A,B$ in $dC$.
In contrast the [scalar and partner example](../../../../sources/LLC_main.tex#L4159)
with fundamental trace norms gives
$$
 Q_1\big(G\,\operatorname{Tr}(\gamma^2\beta_1)\big)
       =\frac{g^2\xi\eta}{64\pi^2}
                (-4\tau)\operatorname{Tr}([A,B]^2).
$$
Indeed the two color tensors contract to
$-\operatorname{Tr}([A,B]^2)/\tau$ before the common factor
$4\tau^2$. The commutator traces are $-8,-2$, giving $16,4$
in units of $g^2\xi\eta/(64\pi^2)$. The example needs no input
derivative. Again all fields may be padded by zero.

## Consequence for a deformed substitution

Suppose a graded commutative algebra with differential
$D=D_0+\hbar D_1+\cdots$ maps to D3 cochains by
$I=I_0+\hbar I_1+\cdots$. Assume $D_0$ is a derivation,
$I_0$ an algebra map, and $\mathbf Q I=I D$. No derivation
rule on $D_1$ is required. For an odd operator $d$ denote
its ordinary product defect by
$$
        B_d(u,v)=d(uv)-(du)v-(-1)^{|u|}u(dv).
$$
Write the first defect of the even substitution as
$$
        K(u,v)=I_1(uv)-I_1(u)I_0(v)-I_0(u)I_1(v).
$$
If only the single fields are changed before ordinary
substitution, $K=0$. We can allow arbitrary $K$ taking values
in $\operatorname{im} I_0$. For the even test pairs above,
the coefficient of $\hbar$ in the chain identity gives
$$
 \begin{aligned}
 B_{Q_1}(I_0u,I_0v)
     &=I_0 B_{D_1}(u,v)+K(D_0u,v)+K(u,D_0v)-Q_0K(u,v).
 \end{aligned}                                                  \tag{3}
$$
This follows by subtracting the identities for $u$ and $v$
from the one for $uv$ and using $Q_0 I_0=I_0D_0$.
Thus the left side must belong to $\operatorname{im} I_0$.
If this image consists of the character coefficients and their
products and contains the tested singles, (2) contradicts (3).
The pencil test also applies at $N\ge3$. An actual first-order
correction to the individual fields, even one using arbitrary
D3 information, cancels from (3).

The same argument excludes any extension of the image by a
fixed finite list of scalar cochains, provided it still contains
the tested singles and $K$ takes values in the image.
Indeed restrict (1) to polynomials $f$ of degree at most $m$
without constant term. On this family every character coefficient
is fixed. Each additional homogeneous scalar cochain takes values
in one parity of the exterior algebra of $\xi,\eta,\zeta$,
giving at most four ordinary coefficient functions. Polynomial
operations on $k$ such cochains can produce a field of ordinary
coefficient functions of transcendence degree at most $4k$.
By (2) and (3) they must produce all $\binom{m+2}{2}-1$
independent polynomial coefficients of $f$. Necessarily
$$
                      4k\ge\binom{m+2}{2}-1 .
$$
Here polynomial cochains at each jet degree suffice. A finite
list of **fields with all their jets** would be infinitely many
scalar cochains and is not ruled out. The point of (3) is to
identify the extra data needed at first order. A genuinely new
two-input contact outside the image is allowed in the
[marked construction](../../../../sources/LLC_main.tex#L4175).

## Exact replay

The [program](character-contact.py) uses the
[component fans](../../code/ternary_product.py). It reduces the
30 derivative-free quadratic readings to 17 independent ones
in the centered two-color sector. All 153 unordered pairs pass
the first-variation span test, including 99 nonzero responses of
total rank 48. Adding the single-derivative response of (2) to
the character products in its degree raises rank from 22 to 23.
The direct checks include 3,096 character evaluations on (1),
all five positive tangent multiindices through degree two, the
two characteristic polynomials and the two commutator traces.

Reproduce the [record](character-contact.json) with

~~~sh
python3 -B character-contact.py | cmp - character-contact.json
~~~
