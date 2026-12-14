# The sharp uniform power for a free graviton basis

In the perturbative physical relative complex of
[the regular-slice calculation](regular-jet.md), use its generators
with one equivariant choice. For a ghost derivative of order
$\alpha$ average the choices of singled-out axis $a$ using
weights $\alpha_a/|\alpha|$, omitting axes of weight zero.
This completely symmetrizes the tangent indices. The linear
term, triangularity and all the cost estimates are unchanged.
The [secondary bracket calculation](regular-action.md) uses this
bound to compare arbitrary pairs of inputs with the diagonal theory.

For **every** $N\ge2$, both full and traceless matrices, the
least uniform nonnegative exponent taking the weight-$W$
relative cohomology into this free supercommutative subalgebra
by marked multiplication with $\Delta$ is
$$
 \boxed{\displaystyle
        \max(0,W-1),\qquad W=E-R_1 .}                           \tag{1}
$$
This includes all tangent jets and all mixed normal counts.
The dressing and its boundary primitive are polynomial.
The all-graviton algebra can be larger. For that target
(1) is an upper bound. This distinction matters because
the [sharp example](regular-jet.md#exact-minimum-for-the-selected-generators-at-k0)
uses a graviton outside the basis. As in the preceding note,
we make no extrapolation to finite physical coupling.

The [two-color argument](../../../../notes/reviews/2026-12-13-doublet-jet.md)
uses spin to exclude a Cartan pole, then removes a possible
primitive residue on the nilpotent orbit. At higher ranks
two more issues arise. The residue can involve transitions
to other eigenvalues, and a correction on a generic double
eigenvalue need not be polynomial in the original matrices.
We handle both below.

## Where a pole could occur

We spell out the use of the
[descent estimates](regular-jet.md#polynomial-descent).
Write $A=\gamma^1$, $V=\prod_{i<j}(\lambda_i-\lambda_j)$
on its regular diagonal slice and $\Delta=V^2$.
A cost bound $b$ allows pole exponent $b+r$ in $V$ on
a term with $r$ letters other than $A$.
We use the filtration by $k=\min(\theta_2,\theta_3)$ and
also the two gradings
$$
                 \theta_2-\theta_3,\qquad
                 g'=\text{letter count}-\theta_1 .
$$
All products add these two gradings. At order $j$ a fan
changes the letter count by $1-j$ and decreases each
odd count by $j$. Hence it preserves the first grading
and raises $g'$ by one. The contraction in the
[linear pairs](regular-jet.md#the-regular-slice-and-a-pole-estimate)
lowers $g'$ by one. Generators, change of variables and
extension by traces respect both gradings.

Use the highest weight $s$ of the tangent $SL_2$, i.e.
the representation $\operatorname{Sym}^s$ of the defining
doublet. All linear operations in the descent preserve the
representation type. Spin contractions are determinants,
derivative transfers use the same scalar coefficients on
both axes, and the generator list includes complete
symmetric tensors. Color manipulations can be performed
on ordered tensor slots before symmetrizing with the
graded signs. All cost bounds concern filtrations stable
under this action. We may work in a fixed type $s$ and
fixed values of the two gradings. The finite polynomial
calculations use complete reducibility of finite-dimensional
$SL_2$ representations.

For $W\ge2$ subtract the $r=1$ terms as in the previous
proof and dress by $\Delta^{W-1}$. An initial term with
counts $r_0,k_0$ contributes at level $k$ with cost at most
$$
                    -2W+2-r_0+k_0-k .
$$
In particular $r_0\ge k_0$ suffices at $k\ge1$.
At $k=0$ the previous proof suffices unless the type
being treated contains an input with $r_0=k_0\ge2$.
No separate closedness of this input is assumed. The
estimates are applied to the whole cycle in each type.
The new terms from removing $r=1$ have $k\le1$.
In the remaining case every positive letter of a term with
$r_0=k_0$ uses both indices 2 and 3. Consequently
$$
 \theta_2-\theta_3=0,\qquad
 s\le W-2k_0\le W-4,\qquad g'\le k_0.                          \tag{2}
$$
Indeed it has only $W-2k_0$ tangent indices.
If $s=W-4$ then $k_0=2$, so at this type a primitive
has $g'\le1$.

Only the **last** level is left, with cost $b=-2W+2$.
Here $\theta_2=\theta_3=0$, so the only positive letters
are tangent derivatives of $A$ and of the normalized
ghost $Z_\varnothing$. The latter have $g'=1$ and the
former have $g'=0$. No positive fan or product correction
can act at this level.

## The leading Cartan coefficient

By [the triangular inverse](regular-jet.md#changing-coordinates-with-and-without-shifts)
the polynomial in selected generators could have a pole only
in terms with exactly $W$ positive generators, and the
denominator then divides $V^2$. All these generators have
weight one. Consider a collision of just two eigenvalues.
In the linear inverse of the power matrix
$M_{pi}=\lambda_i^p$, the matrix $V M^{-1}$ has rank one
at this collision by the cofactor formula. The same
statement with rank at most one holds upon adjoining the
row of ones with right hand side zero for traceless inputs.

For clarity, in the inverse for a weight-$m$ diagonal
letter, a term with $m$ positive generator factors uses
at most $2m-1$ inverse matrices. The factor count follows
by the linear leaf and nonlinear recursion of (4) in the
preceding note. To contribute to the possible coefficient
of $V^{-2}$ **every** bound must be attained, so all
inverse matrices at the weight-one leaves are read after
scaling by $V$ and setting the two eigenvalues equal.
At each leaf this retains only one common linear combination
of the trace rows. The possible residue is therefore a
homogeneous polynomial in one even tangent doublet and one
odd tangent doublet. With $a$ odd factors its representation
is contained in
$$
                    \operatorname{Sym}^{W-a}\mathbb C^2
                       \otimes \Lambda^a\mathbb C^2 ,
                        \qquad 0\le a\le2 .
$$
The lowest possible highest weight is $W-2$, contradicting
(2). Thus the pole coefficient vanishes at every generic
pair collision. The remaining single $V$ cancels by
alternation, exactly as in the preceding proof. This
gives the polynomial graviton lift with cost $b$.
After subtracting it the classical remainder has zero
Cartan restriction.

## A residue at a defective matrix

The classical contraction gives an invariant rational
primitive $H$ of cost at most $b+1=-2W+3$ on the regular
slice. Use the trace extension without any one-letter
subtraction. At count $r$ it costs $r$ additional inverse
powers of $V$. For $r<W$ the possible denominator at most
$V$ cancels by permutation averaging. At $r=W$ the possible
$V^3$ reduces to $\Delta$ by the same argument. Write
$F=\Delta H$, now polynomial. Since $Q_0H$ was the
polynomial remainder, $Q_0 F$ is divisible by $\Delta$.
We will construct an invariant polynomial $J$ for which
$$
                      F=Q_0 J\quad\text{on }\Delta=0.          \tag{3}
$$
Then $(F-Q_0J)/\Delta$ is the required polynomial primitive.
It suffices to prove (3) on the dense defective stratum
by [reducedness of the matrix discriminant](regular-jet.md#the-last-possible-pole-of-a-primitive).

Let the generic defective double eigenvalue be $c$ and
write the distinct remaining roots as $\lambda_j$,
$j\ge3$. In the double block choose the family
$$
       A(t)=\begin{pmatrix}c&1\\t^2&c\end{pmatrix}
              \oplus\operatorname{diag}(\lambda_3,\ldots,\lambda_N),
       \qquad \lambda_1=c+t,\quad\lambda_2=c-t .
$$
Take $P$ to be the matrix unit in position $(1,2)$,
$I$ the identity on that block and zero elsewhere, and
$E_j$ the diagonal matrix unit for exterior index $j$.
Put
$$
 R(z)=\prod_{j\ge3}(z-\lambda_j),\quad D=R(c),\quad
 V_0=\prod_{3\le i<j}(\lambda_i-\lambda_j),\quad B=D^2 V_0 .
$$
For the spectral matrices along this family,
$V/(2t)$ at $t=0$ equals $B$, and modulo $t^2$
$$
       V E_{1,2}=B(\pm P+t I),\qquad V E_j=2t B E_j .          \tag{4}
$$
These formulas follow from the spectral matrices of the
displayed block. Empty products equal one.

In the count-$W$ extension a typical summand of $F$ is
a polynomial coefficient times a product of traces with
$W$ inserted matrices $V E_i$, divided by $V$. The
permutation average is understood. Evaluate at $t=0$ by
taking the linear coefficient of the numerator divided
by $2B$. All resulting terms have the common factor
$B^{W-1}$ and otherwise polynomial coefficients in the
roots. Only first tangent jets occur. Denote them by
$$
 U_i=\partial_i A,\quad v_i=\partial_i Z_\varnothing,\quad
 X_i=\operatorname{Tr}(P U_i),\quad Y_i=\operatorname{Tr}(P v_i),
 \qquad i=x,y .
$$
In particular
$$
 Q_0 U_i=v_i A-A v_i,\qquad Q_0v_i=0,\qquad
 Q_0 X_i=Q_0 Y_i=0
$$
at this matrix. A derivative of the polynomial coefficient
uses only $P$ insertions. The rank-one identity
$P M P=\operatorname{Tr}(P M)P$ reduces the term to a
polynomial in $X,Y$ and it vanishes by (2).
Every other term has one exceptional insertion $I$ or
$E_j$ and $W-1$ copies of $P$, in some trace cycles.

## Inside the block and the diagonal singlets

An exceptional insertion in a one-letter trace gives
$\operatorname{Tr}(I M)$ or $\operatorname{Tr}(E_j M)$.
In a longer cycle the exceptional $I$ gives the factor
$$
   \operatorname{Tr}(P M I N)
      = M_{21} N_{11}+M_{22}N_{21}.
$$
This formula uses the given order also for odd entries.
All other letters supply $X,Y$ by rank one.
Thus there is at most one extra tangent doublet. The
least possible highest weight is now $W-4$, by tensoring
the preceding two-doublet calculation of degree $W-1$
with another defining representation. For this weight (2)
allows at most one ghost in the primitive. The extra
doublet must be even and one common $Y$ must occur,
since otherwise the lowest highest weight is $W-2$.
The possible extra doublets are
$$
       D'_i=\operatorname{Tr}(I U_i),\quad
       \operatorname{Tr}(E_j U_i),\quad
       H_i=(U_i)_{11}-(U_i)_{22}.
$$

Use $\langle X,Z\rangle=X_x Z_y-X_y Z_x$.
The representation of weight $W-4$ occurs with multiplicity
one in $\operatorname{Sym}^{W-2}\mathbb C^2\otimes
\mathbb C^2\otimes\mathbb C^2$, by applying the two-doublet
tensor rule twice. It is realized by
$$
                    f(X)\langle X,D'\rangle\langle X,Y\rangle,
                    \qquad \deg f=W-4.                         \tag{5}
$$
For a singlet $D'$ or $D'=H$ this follows by inserting
the two alternating contractions. The term is taken with
the common factor $B^{W-1}$ understood. The change of
tangent basis uses only numerical coefficients.
Trace-zero relations among singlet directions are linear
with constant coefficients and do not change this argument.

Define
$$
      T=\operatorname{Tr}\big(P(U_x I U_y-U_y I U_x)\big)
        =\langle X,H\rangle .
$$
Here keeping the block matrix $I$ removes transitions
to the other roots. Since $Q_0 H_i=-2Y_i$,
$Q_0 T=-2\langle X,Y\rangle$. Consequently a primitive
of (5) on this stratum is
$$
 \begin{cases}
  -f(X)\langle X,D'\rangle T/2,&D'\text{ a singlet},\\
  -f(X)T^2/4,&D'=H.
 \end{cases}                                                    \tag{6}
$$

## Transitions to a different root

An exceptional $E_j$ in a longer cycle gives precisely
$$
           \operatorname{Tr}(P M E_j N)= M_{2j}N_{j1}          \tag{7}
$$
times the common $X,Y$ factors, with $M,N$ first jets.
The sum for each $j$ is separately $Q_0$-closed by (3)'s
necessary condition $Q_0F=0$ on the stratum. Indeed
$Q_0$ preserves the two positions and does not mix these
terms with the previous cases. On the left position,
$Q_0(U_i)_{2j}=(\lambda_j-c)(v_i)_{2j}$, and the right
position has the opposite coefficient.
Reverse the left variation by sending
$(v_i)_{2j}$ to $(U_i)_{2j}/(\lambda_j-c)$ as an odd
derivation, killing the other letters. The anticommutator
with $Q_0$ counts the left position, present exactly once.
Applying this contraction to the closed sum gives its
primitive, with only one additional root denominator.
Products can always be kept in trace order with the
exterior signs.

We need a sharper form at $W=4,5$. Then (2) forces
$k_0=2$. Thus the primitive $H$ has at most one ghost,
so the new primitive from reversing the left variation
has only even letters. The only representation of weight
$\le W-4$ is again the single copy of weight $W-4$.
It has the form
$$
    f(X)\operatorname{Tr}(P U_* E_j U_*),\qquad
             U_*=X_x U_y-X_y U_x,\qquad \deg f=W-4,            \tag{8}
$$
with the factors $B^{W-1}$ and $1/(\lambda_j-c)$ still
understood. This time the two alternating contractions are
with the two distinct off-block positions.


## Simultaneous polynomial extension

It remains to lift (6)–(8) from one generic Jordan stratum
to a **single polynomial in the original fields**. This
requires control when more roots approach each other.
The following formulas are identities on the chosen stratum,
with $A=A(0)$.
$$
 \begin{aligned}
   P&=(A-c\,1)R(A)/D,\\
   I&=R(A)/D-R'(c)P/D,\\
   L_j(z)&=\prod_{\substack{\ell\ge3\\\ell\ne j}}
                       \frac{z-\lambda_\ell}{\lambda_j-\lambda_\ell},\\
   E_j&=L_j(A)-L_j(c)I-L_j'(c)P .
 \end{aligned}                                                  \tag{9}
$$
Here $1$ denotes the full identity matrix. The interpolation
relations follow by evaluation on the simple roots and by
first Taylor expansion on the double block. The coefficients
of $L_j$ have denominator dividing $V_0$.

For each term in the primitive retain $B^{W-1}$.
We show that after substitution its denominator clears
with **at least $D^2 V_0^2$ left as a factor**.

* In $T$ one can replace $I$ by $R(A)/D$ since the $P$
  term gives $\langle X,X\rangle=0$. In
  $\langle X,D'\rangle$ for a singlet do the same and
  drop the explicit $P$ term of $E_j$ as well. Thus $T$
  and each such bracket cost at most $D^2$ in the
  denominator, with one possible additional $V_0$ in
  the singlet bracket. The $W-4$ other copies of $X$
  cost $D^{W-4}$. In (6) this leaves at least
  $D^{W-2} V_0^{W-2}$.
* In the general transition primitive there are $W-1$
  copies of $P$ costing $D^{W-1}$, one $E_j$ costing
  $D^2 V_0$, and the inverse root costing one more $D$.
  This leaves $D^{W-4}V_0^{W-2}$, enough for $W\ge6$.
* In (8) one can replace $E_j$ by $L_j(A)$ outright.
  Indeed $\operatorname{Tr}(P U_*)=0$, so the term
  with another $P$ vanishes. For the $I$ term apply
  the two-by-two Cayley–Hamilton identity to the double
  block of $U_*$. Its square pairs to zero with $P$
  since both that block and the identity pair to zero.
  Thus (8) uses at most $D^W V_0$ in the denominator,
  and leaves $D^{W-2} V_0^{W-2}$ also at $W=4,5$.

The indicated multiples are polynomial expressions in
$c,\lambda_3,\ldots,\lambda_N$ and the original matrix
entries, made of invariant traces. Symmetrize the simple
roots. To extend a term $D^2 V_0^2$ times such a polynomial,
sum over all unordered pairs $\{a,b\}$. In the polynomial
factor substitute $c=(\lambda_a+\lambda_b)/2$ and take
the remaining roots as the simple list. Replace the explicit
$D^2V_0^2$ by
$$
   \prod_{\ell\notin\{a,b\}}
        (\lambda_a-\lambda_\ell)(\lambda_b-\lambda_\ell)
   \prod_{\substack{i<j\\i,j\notin\{a,b\}}}
        (\lambda_i-\lambda_j)^2 .
$$
At a single double root all summands except its pair vanish,
and that summand gives exactly the prescribed value. The
sum is symmetric in the free eigenvalues. Express it in
characteristic coefficients of $A$ and then impose trace
zero if desired. This constructs $J$ polynomially.
Because $Q_0 A=0$ in the relative computation, (3) holds
on the entire dense stratum by the trace identities and
conjugation. This completes the last-level correction.

The lower bound $W-1$ for each $W\ge2$ is unchanged by the
symmetrized choice of the ghost generators, since none of
them contributes on the two-scalar family in the preceding
note. Weight zero and weight one need no dressing. This
proves (1).


## Exact checks

The [replay](sharp-jet.py) checks both matrix types in ranks
two through nine. It computes the value and derivative of
each scaled spectral matrix directly from its defining product,
tests the rank-one inverse, and checks 5,784 assignments of a
double root and a candidate pair. It verifies 96 block and
432 singlet variations, 896 signed two-position contraction
identities and 336 nonzero transitions with the denominators
cleared at $W=4$, including their $Q_0$ variations.
It separately checks the tangent character multiplicities and
remaining denominator powers through weight 128.

~~~sh
python3 -B sharp-jet.py | cmp - sharp-jet.json
~~~
