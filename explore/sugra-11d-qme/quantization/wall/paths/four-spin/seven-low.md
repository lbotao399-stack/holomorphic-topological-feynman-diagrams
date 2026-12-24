# Two low tests for the seven-vector descent

Consider the first single triple in the [free six-vector equation](six-free.md)
with five old metric currents. Write the three terms as
$$
    \int\alpha_1\wedge C_4-4\omega_2\wedge B_3+6\eta_3\wedge E_2 .
$$
Their vector counts are $8,7,6$ and the subscripts are spatial form
degrees. In the [coefficient-first conventions](one-mark-descent.md)
one has
$$
      \partial\nabla\alpha_1=0,\qquad \nabla\omega_2=\partial\alpha_1,\qquad
                    \nabla\eta_3=\partial\omega_2 .
$$
The first equality follows also by applying $\nabla$ to the second.
Here $\partial$ is the spatial exterior derivative and $\nabla$ the
point transport on forms. This triple is sourced by the eight-vector
pure term. In particular $\nabla\omega_2=0$ is not assumed.

The integrated transport group at four vectors and five closed
two-forms vanishes at determinant nine. To see this, distinguish one
of the two-forms and use [both gradient sequences](../../../odd/sextic/#from-six-forms-to-five).
All translations stay exact at the relevant degrees by the same
bound, now $5(9+j)>5+4j$ for $j$ positive vector slots. The last
integrated test at two positive vectors with four two-forms has
ordinary vector degree $7$ and principal weight
$2(47-8)-2\cdot2-4-10=60$, covered by [fixed-count vanishing](../../extension.md).
For the two point tests keep the other four two-forms labelled.
The only additional tensor is a scalar at degree three and a
covector at degree four. Positive linear cohomology uses strict
degree zero or one and vanishes by [rank-four scaling](../marked-scaling.md#point-assertion)
on the symmetric forms.

By [passive vanishing](passive.md), the strict degree-three and
degree-four tests need only the quadratic transport row. Use the
[first labelled two-form](labelled/#the-quadratic-complex) at momentum
degree $m$ and leave the other three passive. The two targets after
removing the mark are $(9,9,9,9,9)$ and $(9,9,9,9,8)$. Already
this first differential gives the [ranks](seven-low.log)
$$
\begin{array}{c|c|r|r|r|r}
  h&m&\text{types}&\text{middle}&\text{incoming}&\text{outgoing}\\\hline
  3&8\text{ to }11&13&17&0&17\\
  4&5\text{ to }13&224&1683&97&1586
\end{array}
$$
Every row is exhausted weight by weight, with the same answer over
both test fields. Averaging over all five forms gives the asserted
integrated vanishing.

Consequently **if** the two point groups
$(s,h,p)=(5,6,1),(5,5,0)$ vanish, with $p$ the complementary
mark rank, the whole three-term descent above is removable.
Indeed they supply
$$
       \nabla\zeta_4=\partial\eta_3,\qquad
       \nabla\zeta_5=\partial\zeta_4 .
$$
The integral of $\zeta_5$ is closed at four positive vectors.
The preceding integrated result replaces its primitive in the
[spatial descent](one-mark-descent.md#six-two-forms). All vector
degrees there are increased by two, leaving the signs unchanged.
This argument proves the low tests alone. It makes no assertion
about the two higher point groups.

Run with Python and python-flint.
~~~sh
python3 -IB seven-low.py 1009 | cmp - seven-low.log
python3 -IB seven-low.py 1013 | cmp - seven-low.log
~~~
