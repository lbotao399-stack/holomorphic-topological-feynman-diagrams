# Two labelled adjoint slots in the composed first contact

## The pure projection of the primitive

Use the [first loop](../spin-contact.md) at the skew and spinor tangent
$\mathscr R$. Write $b$ for the derivative of $Q=[\Psi,\Psi]/2$ on
spinors and $c$ for the derivative of $\rho(A)\Psi$ on the skew field.
These are the [off-diagonal entries](mixed-mark.md#one-oriented-mixed-mark)
with the variations on the right. For an even skew-adjoint operator
$u$ and an odd operator $v$ on adjoint scalars take the even marks
$$
 H_0=\begin{pmatrix}u&0\\0&0\end{pmatrix},\qquad
 H_1=\begin{pmatrix}0&-v^\dagger b\\c v&0\end{pmatrix}.
$$
Here $\dagger$ includes integration by parts in the fixed volume.
Let $S'$ be the two-spinor component of
$\mathcal W'_{\mathscr R}(H_i)$ for either $i=0,1$ and let $B$
denote the first spinor-to-pure loop.

Take each coefficient of the operator before substitution, by
linearity as a tensor product of two independent skew labels
$M_1,M_2$ with a scalar jet coefficient. This tests every matrix
entry, with the skew projection applied to $u$. In formal
contractions let $\Pi$ keep the terms on five nonempty cycles
with the two labels in the same cycle, before any cyclic Lie
projection. Then
$$
                              \Pi B S'=0 .                        \tag{1}
$$
With coefficients frozen, the pure differential commutes with
$\Pi$. A gauge splitting inserts a commutator in one cycle, and
transport changes spatial labels only. Neither changes the incidence
of $M_1,M_2$. Integration by parts and adjoint transpose transfer
momenta or exchange the labels, respecting this incidence. This
argument uses formal traces before the dimension-sixteen evaluation.

The two marks are the Hessians on the distinct indicated slots
in the following auxiliary functionals. The sign on the upper right
of $H_1$ moves the odd skew variation to the left of $v$.
Differentiating in the spinors first gives the lower left block
by the [graded pairing](../coupled-nine/secondary.md#the-sourced-coefficient).

Apply the [second derivative
identity](../second-contact.md) to the auxiliary marks
$$
       I_v=\langle Q,v(A)\rangle,\qquad
       I_u=\tfrac12\langle A,u(A)\rangle .
$$
For this identity hold the operator coefficients fixed. They may
carry arbitrary independent momenta, with no contraction on those
coefficients. The unmarked skew arguments in these auxiliary marks
may have zero derivatives. The heat identity before passing to
positive jets is an [identity for arbitrary insertion polynomials](../../heat.md#the-two-identities).
In particular, one can take a separate uncontracted external field
for the coefficient, with zero bracket and no propagator on it.
Polarizing in it and integrating by parts retains its full momentum.
The trace argument of the second derivative uses the same formal
scalar trace on polarized coefficient labels. In applying (1) only
the Hessian with both marked slots used is retained, so the ordinary
external slots of $S'$ have their usual positivity.

* In $T^{[2]} I_v$ a surviving mixed cut uses the marked $A$ and
  one spinor. This gives $H_1$ with one ordinary off-diagonal
  action. Any uncut $A$ remains in its own trace with the associated
  label and cannot be joined to the other label by $B$. In
  $T^{[2]} I_u$ the two skew cuts give $H_0$ with two ordinary
  off-diagonal actions. The auxiliary marks have no explicit vector
  arguments on which a first bulk substitution could act.
* The first pure loop on $I_v$ leaves one such separate marked $A$
  and at most three spin traces. A second tree preserves the
  separation. For the second skew loop to undo it one cut must be on
  this $A$ and one in another cycle, joining the two cycles and
  leaving at most three. The first pure loop on $I_u$ has a single
  adjoint chain. A skew loop adds at most one cycle and a tree at
  most two. Thus the purely skew part of the composition in the
  second derivative identity has no retained term.
* A direct second contact on $I_v$ can consume the two spinors
  only in a theta. If the $A$ is cut too, this is a trivalent mark
  with the two spinor flags at one endpoint and a third skew flag
  on the other arm. The [two-arm bound](../theta-contact.md#the-two-spinor-arms)
  gives at most three cycles. The two endpoint labels are
  independent, with one propagated through a string of skew
  commutators. There is no contraction between these two labels
  which could split a cycle. For $I_u$ the forest contracts each
  cut against a Lie word, leaving the two labelled cycles separate.
  In a skew theta the two cuts on different cycles gain at most
  one trace each and cannot give five cycles. In a theta with spin
  edges the two marked skew flags are on the skew arm. The same
  two-arm bound applies, again with independent endpoint labels.
* The same bounds apply with the zero-order differential on
  $I_v,I_u$. Its variation of $Q$ gives $RQ$, so the spinor
  endpoint is still one skew action, including a possible
  commutator or scalar derivative. Derivatives on a whole $Q$
  can be moved onto its coefficient. An $A$ is replaced by a
  transported $A$, by a commutator of two $A$'s, or in the spinor
  substitution by $Q$. Thus the one cut through a commutator
  gives a skew segment with an adjoint action. Two cuts through
  that commutator leave the other labelled slot uncut unless a
  third cut is made in an all-skew theta. With three such cuts
  the two original labelled cycles can produce at most three new
  segments at the mark. A four-spinor mark does not enter the
  direct second contact.

These counts annihilate both terms involving $T_2$ and the pure
first-loop composition under $\Pi$, proving (1). In counting direct
second contacts the time and momentum restrictions are those of the
second derivative identity. The operator adjoint transfers momenta
without changing which flags or skew labels are present.
