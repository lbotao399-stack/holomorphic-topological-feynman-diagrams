# Reflection of a star with sources on its arms

A trivalent star can always be integrated against a triangle with
**no perimeter denominator**, even if some arms contain sources.
The price is a rational factor involving the tree polynomial of
the exterior. Below, exact modular witnesses locate both kinds of
poles on 400 source-adjacent stars in the five-loop census.

## Radial reflection

Let a strictly convergent scalar term have tree-complement denominator
$U^q$ and positive integer powers $a,b,c$ on a trivalent star.
Keep the three neighbours distinct. Assume the exterior obtained by
deleting the centre is connected. With the exterior resistances fixed,
the polynomial has the form
$$
  U=A(t_1t_2+t_1t_3+t_2t_3)+B_1t_1+B_2t_2+B_3t_3+C.
$$
Here $A$ is the exterior tree-complement sum, by adjoining the centre
as a leaf. The positive constant in the arm variables $C$ is the
tree-complement sum after contracting all three arms. Every power is
less than $q$ by convergence as one resistance tends to infinity.

Use the [star substitution](../../bulk3-star/README.md#transfer-at-the-original-denominator-power)
with private triangle resistances $x,y,z$, perimeter $P=x+y+z$ and
$(t_1,t_2,t_3)=(xy,xz,yz)/P$. Write $r=a+b+c-q$. The triangle polynomial is
$$
  U_\triangle=PU=Axyz+Q+C P,\qquad Q=B_1xy+B_2xz+B_3yz.
$$
For $r\le0$ keep the usual polynomial numerator. For $r>0$ replace
the entire triangle integration by
$$
\begin{aligned}
 &\int_{(0,\infty)^3}
  \frac{x^{a+b-1}y^{a+c-1}z^{b+c-1}}{P^r U_\triangle^q}\,dx\,dy\,dz\\
 &\qquad=\left(\frac{C}{A}\right)^r
  \int_{(0,\infty)^3}
  \frac{x^{q-c-1}y^{q-b-1}z^{q-a-1}}{U_\triangle^q}\,dx\,dy\,dz .
\end{aligned}                                                     \tag{1}
$$
Thus the three new powers are positive and strictly below the level.

Indeed write $(x,y,z)=\rho(u,v,w)$ with $u+v+w=1$.
The first numerator equals $(xyz)^r$ times the second.
At fixed positive fractions the first radial integral is
$$
 \int_0^\infty
  \frac{\rho^{q+r-1}\,d\rho}{(Auvw\rho^2+Q(u,v,w)\rho+C)^q}.
$$
The substitution $\rho=C/(Auvw\sigma)$ changes the radial exponent
to $q-r-1$ and gives the factor $(C/(Auvw))^r$.
The angular factor $(uvw)^r$ cancels. This proves (1).
There is no endpoint subtraction. The same calculation gives $r<q$
by convergence at infinity. Fix an exterior resistance for the
projective scale. Positivity and the original convergence allow
the substitution term by term, and both sides have the same total
homogeneity since $\deg C-\deg A=2$.
This argument applies at any integer level, including the convergent
scalar expansions of [current words](../residual.md).

## A finite obstruction to polynomial transport

Take the bare inputs outside the three
[angular routes](../routes.py) and the [two-star catalogue](scalar.py),
using the original gap set of the route search. Of these 63 graphs,
four have no centre disjoint from all source chains. In 56 the
maximum independent set of such centres has size one. In the last
three, 312, 313 and 314, the only pair is $(0,7)$ and its terminal
is the octahedron. Of the $63\cdot8=504$ possible centres, 400 meet
source chains and 104 do not.

For **every one of the 400**, collecting the full signed density,
including all fraction integrations, leaves a pole in $P$ under
the direct star substitution. Applying (1) to all terms with $r>0$
leaves a pole along the exterior polynomial $A$ instead. The table
gives lower bounds witnessed individually for the two procedures.

| Witnessed order | Direct perimeter | Reflected exterior |
|---:|---:|---:|
| 3 | 6 | 6 |
| 4 | 292 | 292 |
| 5 | 32 | 32 |
| 6 | 68 | 70 |
| 7 | 2 | 0 |

These are obstructions to the indicated polynomial numerator
transfers with fixed $U_\triangle^8$ denominator. They leave open
combinations of additional integrations, relations among graphs or
alternative changes of variables.

### Certificate for the perimeter

Let $N$ denote the integrated [linear minor](../../../nonSP/verify/k4_periods/README.md)
before the series Jacobian and up to its nonzero constant prefactor.
The determinant has size and total degree 24. It has degree at most
four in all resistances of any one chain together. The four
fraction variables are integrated by a three-node interval rule
verified through degree five in the field of prime order
$1000000009$. On a three-segment chain use fractions
$(u,(1-u)v,(1-u)(1-v))$ and Jacobian $1-u$. Thus this rule is
exact on the full polynomial, including the Jacobian.

Let $n$ count bivalent vertices on the three arms. Their series
Jacobian supplies $n$ powers of the arm resistances. The star
Jacobian and the transformed denominator contribute $xyz P^5$
at level eight. To test the resulting order, evaluate $N$ at
$(xy,xz,yz)$ on the arms and at $P T_j$ for all exterior resistances
$T_j$. Homogeneity requires division by $P^{24}$. The total
explicit perimeter exponent is therefore $-19-n$.
Set $x=1,y=3,z=P-4$ and $T_j=j^2+7$ using the zero-based
chain order of the [replay](obstruction.py). All omitted monomial
factors are units at $P=0$. The polynomial has degree at most 24
in $P$, so values at $0,\ldots,24$ recover every coefficient. A
nonzero coefficient of degree $d<19+n$ proves a pole of order
at least $19+n-d$ over the rationals. A modular zero alone gives no
such conclusion.

### Certificate for the exterior

Use the same exterior times, changing a single one to a nonzero
simple root of $A$, with $C$ still nonzero. The finite difference
of $U$ in the first two arms gives $A$. This polynomial is affine
in each exterior resistance. A nonzero slope modulo the prime
therefore lifts the selected root to a rational root with denominator
prime to the modulus.

Evaluate $N$ on the three arms $(s,3s,7s)$, again interpolating
degrees zero through 24. A nonzero coefficient of degree $h$
belongs to the class $r=h+n-5$. The corresponding reflected
numerator, before its factor $(C/A)^r$, is nonzero at
$(x,y,z)=(1/7,1/3,1)$. Indeed $(xy,xz,yz)$ is then a common
multiple of $(1,3,7)$ and the conversion removes only nonzero
monomial factors. Distinct positive $r$ give distinct triangle
degrees $2q-3-r$. They cannot cancel one another. The unreflected
classes have no exterior denominator. This proves the asserted
pole lower bounds.

The [receipt](obstruction.json) lists each star in centre order as
$[n,d,19+n-d,\text{coefficient},\text{exterior}]$.
For a source-adjacent star the final field records the varied
chain index, root, $C$, positive $r$ and its witnessing coefficient.
The remaining stars have an empty final field.

~~~sh
python3 -B obstruction.py | cmp - obstruction.json
~~~
