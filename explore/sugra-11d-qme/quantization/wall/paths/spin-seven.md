# Nine vectors and seven closed two-forms

Consider the [order-one contact](spin-contact.md) on the pair $(P,Z)$ of the [two-spinor reduction](spin-reduction.md), with $P$ transport closed and containing at least one four-form $C_4$ in every monomial. The prescribed derivative weight is $40+h$ at vector degree $h$. Suppose that
$$
                       d_S Z+\beta P=0\pmod{f\ge7}
$$
through nine vectors, where $f=m-l$ for Clifford degree $2m$ and spinor symbol order $l$. Let $\pi_7$ select products of exactly seven cyclic Lie-degree-two factors in the formal skew traces. Then
$$
                             [\pi_7 T(P,Z)]=0
$$
through nine vectors. At the lowest contributing value of $L=2a+m+l$, with $a$ the number of closed traces, we retain the cutoff in $f$ throughout.

## From the actual equation to the last symbol

The [kernel extension](spin-eight.md#extension-of-the-kernel-test) works through nine vectors. Its enumeration considers every $h\ge6$ up to the maximum allowed by total degree twenty-one. The only extra first-family possibility, at six vectors and positive symbol order, has already been excluded. The other families have no such vector degrees. Thus gauge closure at the higher components suffices, with the outgoing vector equation through six as before. The two-spinor equation in the hypothesis can therefore be obtained from the actual one by subtracting a primitive in the evaluation kernel. The reflection-odd bracket has $m=7,l=0$.

As [before](spin-reduction.md#the-pure-terms), remove the pure component at zero vectors and the component at two vectors with seven two-forms and one four-form. Complete the metric currents and subtract $Z_D$ from $Z$. The contact with $Z_D$ has an intact four-form factor, hence zero projection. The remaining spinor source is $-\beta_4P$, supported on one exterior triple with $l=0$ and the other currents.

A scalar spinor trace with five further actions or fewer has at most $a+\lfloor(m+5)/2\rfloor$ nonempty cycles. Thus $\pi_7$ ignores $L<9$. Only odd values of $L$ occur in the transpose-graded symbols. First work modulo $L<11$. The [high-$f$ calculation](spin-eight.md#keeping-one-fewer-trace) applies unchanged. All its outgoing vector tests are below nine vectors. Remove the error in $f\ge7$ there, and apply the [singleton contraction](spin-reduction.md#removing-the-spinor-derivatives) there. These changes can be made in the original pair by lifting representatives. A subtraction in $f\ge7$ gives zero contact, and a $d_S$-boundary changes the contact by a boundary.

The result at $L\ge11$ consists of currents and exterior triples or quintuples with $l=0$. Their differential is exactly point transport, preserving $L$, even before taking the quotient. Their $f$ is less than seven by the [count](spin-seven.log), also in the terms retaining a four-form. Thus they have no differential spilling into $L=9$. Since the source has the same representative property, the equation at $L=9$ is the one in the associated graded of $L$, still modulo $f\ge7$.

## The symbol at $L=9$

In this symbol the representatives by exterior first-jet paths, currents and powers of the second spinor momentum $\zeta$ form a subcomplex. Here we **include** the singleton paths. To check this directly, a positive derivative on the gauge field acting on the spinor can preserve $L$ only in the following two ways.

* A first derivative supplies two new exterior ends and lowers $l$ by one. This is the [singleton insertion](spin-reduction.md#removing-the-spinor-derivatives).
* A first derivative contracts two exterior ends of one and the same path and closes it. The change in $(a,m,l)$ is $(1,-1,-1)$. Contracting ends of different paths would create no new cycle.

In the second operation, closing a singleton gives the metric current, and closing a triple gives the fourth trace, up to their prescribed scalars. Indeed the odd first-jet exterior path has completely symmetric colour product, so cyclicity makes the trace symmetric also in the added matrix. Its spatial labels are therefore fully alternating. Closing a quintuple gives zero in dimension five. All remaining terms are the positive gauge splitting and the point action of vector fields on the representatives. A nonlinear vector action on the spinor symbol lowers $L$. These statements also hold after the transpose projection, since the lower orders of a transpose decrease $L$.

This subcomplex computes cohomology in the symbol even with $f\ge7$ removed. Filter first by $l$ so the two operations just described strictly lower it. At fixed $l$ and vector count the positive gauge comparison is precisely the [open exterior words and single cycles](README.md#the-open-paths), with the same $m,a$ and the symbol momentum as spectator. It therefore respects both cutoffs. The vector filtration and then the finite $l$ filtration prove the comparison. Since the source lies in this subcomplex, the quotient by it is acyclic and one can take the input in these representatives by subtracting a boundary.

At $L=9$ the cycle bound is $\lfloor(14-l)/2\rfloor$, so only $l=0$ can contribute. To attain seven cycles one must use all five gauge actions and pair each path with a single new gauge matrix. The scalar Clifford trace cannot contract two entries inside its alternating exterior factor. A triple or quintuple then produces a completely symmetric trace of degree four or six. Such a trace, or a pre-existing four-form, gives zero projection.

Only singleton paths and two-form currents remain. With $x$ singletons and $s$ currents the [three possibilities](spin-seven.log) are
$$
                         (h,x,s)=(9,5,2),(9,3,3),(9,1,4).
$$
Indeed $2s+x=9$ and $2+h+2s+x=20$. Remove them in that order. On $l=0$ and $x>0$ the singleton insertion has a right inverse given by replacing a singleton by a momentum, summing over its positions and dividing by $x$ times the nonzero insertion coefficient. This is the polynomial Koszul identity. Its primitive has $(m,l)=(x-1,1)$, the correct transpose sign, and $f=x-2<7$. Its other first-jet term closes one remaining singleton, reducing $x$ by two and adding a two-form. Its transport term still has $l=1$. No other term contributes at this value of $L$. Thus subtracting the full boundary eliminates all three projected terms. In particular no vanishing theorem for the unrestricted high-$f$ complex at $L=9$ is needed.

## The higher symbols and the two cuts

A tree retains a four-form. The skew loop either joins two traces, losing at least one cycle, or cuts one trace twice, gaining at most one cycle. After the pure removals there are at most seven initial traces. In particular a cut on one four-form and one metric current at four vectors leaves at most six traces. Cutting two distinct four-forms at two vectors with five metric currents also leaves at most six. A cut on a single trace must remove the only four-form. By $h+2s+4r=20$ with $r$ four-forms, only the following pure inputs can contribute:
$$
                        (h,s,r)=(4,6,1),(6,5,1).
$$

For $L\ge11$ discard all spinor representatives retaining a four-form. With $b$ triples and $c$ quintuples the [list](spin-seven.log) is
$$
\begin{array}{c|ccc}
 h& b& c & s\\ \hline
 1&0&1&6\\
 1&1&0&7\\
 1&3&0&4\\
 3&0&1&5\\
 3&1&0&6\\
 5&1&0&5
\end{array}
$$
All degree-one coefficients are closed under point transport. A source for the single triple there would require the removed pure component with two vectors and seven metric currents. The [point contraction](marked-scaling.md#point-assertion) applies to all three rows, with at most three exterior factors. Subtract their transport boundaries.

The last two rows couple exactly to the displayed pure inputs. Integrate by parts off the four-form and use the [oriented hexagon](oriented.md#the-two-tangent-operators) with six or five independent metric currents. In each case the coefficient equation is $\nabla\omega=\partial\alpha$. The two marks add to
$$
        d\mathcal W'_R(M_\omega)
                    +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
$$
The last term retains a completely symmetric fourth trace and has zero $\pi_7$ projection. This calculation allows every spatial derivative of the four-form and includes the skew cut with no increase of trace count.

The remaining row has a single exterior quintuple at three vectors. Its coefficient is a scalar $\omega$ by the volume form, satisfying $\nabla\omega=0$. In the same pairing write the corresponding even skew matrix $F_\omega$ by
$$
        \langle u,F_\omega\rangle\,\Omega
                      =6\omega\,\operatorname{tr}\big(u(\partial A)^5\big)
$$
for any commuting skew matrix $u$, absorbing the coefficient of the path in $\omega$. The six is the derivative multiplicity of the symmetric sixth trace. The spinor term is $c\langle\Psi,\rho(F_\omega)\Psi\rangle/2$ integrated against the volume, with $c$ here the gauge bracket coefficient of the oriented wheel. Let $J_\omega A=F_\omega$ and $M_\omega$ be its derivative on the explicit skew letters, keeping the metric currents independent. Gauge covariance and $\nabla\omega=0$ give $[d,J_\omega]A=0$. Therefore the same [tangent identity](oriented.md#the-primitive) with zero curvature insertion gives
$$
            J_\omega\mathcal W(R_S)
             =d\mathcal W'_R(M_\omega)
                  +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
$$
The total wheel uses only the metric pairings. Moving the common determinant's undifferentiated slot onto the varied entry pairs $F_\omega$ with one more skew first derivative. The resulting trace is symmetric in six letters. It is still a single trace of cyclic Lie degree six and its $\pi_7$ projection vanishes. Specializing the metric currents commutes with the differential. This proves the projected contact assertion.

## The ninth bulk equation

After the [seven-vector correction](spin-eight.md#the-bulk-term), recompute the wall consistency identity modulo ten or more vector arguments. The only remaining bulk contribution through this cutoff is the substitution of the metric current into $R_{9,9}$ on seven closed two-forms. The complete formal lift of the modified insertion is closed by the [formal identity](spin-contact.md), before any projection. Lift the equation and remove its trace-kernel error by the [degree-twenty-three test](nine.md), whose outgoing vector tests are all inside the cutoff. Projecting as in the [five-vector equation](fifth.md#the-ninth-equation) now gives a free-current primitive of $R_{9,9}$. The primitive has eight vector arguments. Its differential at nine vectors gives the full correction without a cutoff, preserving all earlier components.

Run the count with
~~~sh
python3 -IB spin-seven.py | cmp - spin-seven.log
~~~
