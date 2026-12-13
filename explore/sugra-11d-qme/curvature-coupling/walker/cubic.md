# The cubic coefficient from primitive potential waves

The [phase calculation](calibration.md) uses the same conversion $a$ on the two three-form components. Here is a sufficient **linear** comparison that implies this equality and excludes contributions to the cubic from the physical antifield terms. In particular it allows the [gravitino antifield mixing](../../../../notes/reviews/2026-12-13-walker.md#what-the-bosonic-comparison-fixes).

## Comparison being tested

Use the flat theory, the minimal metric formulation of the physical theory and its ordinary two-derivative transformations [Haupt, Lukas and Stelle, (2.2), (2.5)–(2.8)](https://arxiv.org/pdf/0810.2685#page=7). Take the flat commuting spinor ghost to be the exterior vacuum. Use the [combined masses](../even-weights/engineering.md) and [residual rotations](../even-weights/physical.md). Require a translation-invariant, local, $SU(5)$-equivariant linear map from the twisted fields to the physical fields and antifields, preserving both gradings and intertwining the two linearized differentials. No dimensionful or charged spurion is allowed. The two classical actions use the same top-form convention. When comparing cubics assume identification of the actions through that order by a local change of variables with this linear part, modulo total derivatives. Only equality on the three linearized modes below is needed at cubic order.

The algebraic part of the linear map is required to agree with the [compact test](compact.md) on the elliptic polarization $dz^5\wedge dy_5\wedge dt$ in the normalized flat frame. This polarization leaves the metric fixed and maps to $a$ times itself in the physical three-form, $a\ne0$. For example this holds if the compact comparison uses the same local map in normal charts without additional background tensors or scales. The mass-zero output on this input can then have no derivatives or curvature dependence. Agreement on a single compact configuration by a map depending separately on the elliptic splitting would not imply this hypothesis.

Under these assumptions the physical cubic on the test, with the common factor $1/(2\kappa_{11}^2)$ removed, is $-a^3$. Consequently $g/\hbar=-\sigma a^3/(2\kappa_{11}^2)$ with the exponential conventions of the phase calculation. No tree equivalence is constructed here.

## One conversion for both types

Write $y_i$ for the antiholomorphic coordinates. The [three-form components (23)](https://arxiv.org/pdf/2111.03049#page=13) of interest are the potential with one antiholomorphic and one real index, $\gamma^{1;1}$, and that with two antiholomorphic indices, $\gamma^{2;0}$. Each has one holomorphic index. The mixed matrix in $\gamma^{1;1}$ is an endomorphism under $SU(5)$. It is spanned by the orbit of the fifth diagonal matrix, since conjugation gives all Hermitian rank-one projectors and we use complex coefficients. Hence on this whole input the mixed physical metric variation vanishes and the mixed three-form map equals multiplication by $a$. These mass-zero outputs are algebraic. On $\gamma^{2;0}$ the trace-free type is irreducible. Indeed contraction splits $V^\vee\otimes\Lambda^2 V$ into $V$ and its irreducible complement by the one-column tensor rule. Here $V$ is the holomorphic tangent. Denote the conversion on that complement by $a_0$.

Test the chain identity on $\gamma^{1;0}=dz^1\wedge dy_3$ with momentum $dt$ and separately $dy_4$. The source differential is the antiholomorphic plus real exterior derivative on this input. Its two outputs are, with the same overall sign,
$$
 dz^1\wedge dy_3\wedge dt,\qquad dz^1\wedge dy_3\wedge dy_4 .
$$
The second lies in the trace-free type. The physical two-form gauge ghost receives an algebraic map from the incident field since both have combined mass $-1/2$. Its exterior derivative contributes the same coefficient in both experiments. The order of the added leg relative to the holomorphic and original antiholomorphic factors is the same. The metric has no derivative-of-diffeomorphism contribution to its $1,\bar3$ component for either momentum. The physical three-form background is zero.

The only additional terms in the two bosonic equations at linear order can be the supersymmetry terms
$$
 2\bar\epsilon\Gamma_{(M}\psi_{N)},\qquad
 -3\bar\epsilon\Gamma_{[MN}\psi_{P]} .
$$
In particular the equations have mass $1/2$, below every antifield mass. On the vacuum spinor $\epsilon$, $\Gamma_i$ creates and $\Gamma_{\bar i}$ annihilates, with $\Gamma_t$ a nonzero multiple of exterior parity. In a spin pairing one can transpose the Clifford products onto the vacuum, up to signs. For the $1,\bar3,\bar4$ output every two-index Clifford product vanishes on it. In the $1,\bar3,t$ output the only possible contribution is $\Gamma_{t1}$ against $\psi_{\bar3}$. Its vacuum value is a nonzero multiple of $\Gamma_1\epsilon$. But precisely that pairing vanishes by the $1,\bar3$ metric equation for the same incident wave, since the twisted output gives no metric. Thus the two transformations have the same three-form coefficient, giving $a_0=a$ independently of the incident gravitino lift.

## Complete linearized tests

Use conserving formal holomorphic momenta, stripping the exponentials from the table. A derivative acts by the corresponding momentum. The orientation is $dz^1\cdots dz^5\,dy_1\cdots dy_5\,dt$.

| Input | Momentum | Polarization |
|---|---|---|
| 1 | $-dz^2-dz^4$ | $dz^1\wedge dy_3\wedge dt$ |
| 2 | $dz^2$ | $dz^3\wedge dy_4\wedge dy_5$ |
| 3 | $dz^4$ | $dz^5\wedge dy_1\wedge dy_2$ |

These modes solve the twisted linear equations. In particular they are independent of the real and antiholomorphic variables. Both the momentum and the holomorphic polarization have zero contraction against all antiholomorphic legs on their own wave. Hence each physical three-form field strength is primitive in these directions. The physical momenta are null, and contraction by the raised momentum kills the potential. Thus the metric and three-form equations at linear order without antifields hold. The flux term in the gravitino equation for supersymmetry also vanishes. After raising indices, a holomorphic covector acts by annihilation. The two holomorphic covectors are orthogonal to the creation directions. At least one annihilation therefore reaches the vacuum even after dropping one index of the four-form.

To include the allowed antifields and all the minimal equations, the [exact test](cubic.py) compares Cartan weights. The following list exhausts the physical components before adjoining their duals. The masses in the table are doubled.

| Coordinate | Tensor | Twice mass | Ghost number |
|---|---|---:|---:|
| Metric | symmetric two-tensor | 0 | 0 |
| Three-form | alternating three-tensor | 0 | 0 |
| Gravitino | vector-spinor | 1 | 0 |
| Diffeomorphism ghost | vector | −1 | 1 |
| Supersymmetry ghost | spinor | 0 | 1 |
| Three-form gauge ghosts | forms of degree $2,1,0$ | $-1,-2,-3$ | $1,2,3$ |

Give $dz^i$ weight $-e_i$, $dy_i$ weight $e_i$ and $dt$ weight zero in a five-entry list, where $e_i$ is the corresponding unit list. Tensor indices of opposite variance are identified by the flat metric. A spinor contributes the indicator of any subset of the five directions. For a weight $u$ and ghost number $h$, the residual charge is $2\sum_i u_i+5h$, subtracting five for a spinor. For every field with twice mass $m$, charge $q$ and weight $u$, include its antifield with data $(3-m,-5-q,-u)$. This gives 1,386 entries.

For an algebraic or differential lift into a given coordinate use $e=0$. For the linearized equation of that coordinate use $e=1$ because the differential raises mass by $1/2$ and charge by five. A necessary condition is that the source wave have
$$
 (m+e)/2\ \text{derivatives},\qquad
 \text{charge } q+5e,\qquad
 \text{weight }u\pmod{\mathbb Z(1,1,1,1,1)}
$$
after the derivatives. Negative and nonintegral derivative orders are impossible. This tests the equations **composed with any allowed lift**, so it includes the terms linear in antifields from the open gauge algebra without requiring their individual coefficients. Each occurrence of a holomorphic momentum contributes its negative unit weight. The first wave's mixed products of its two momentum labels are also tested.

| Input | Allowed lift outputs before using the elliptic test | Allowed nonzero linearized equations |
|---|---|---|
| 1 | Three-form and metric at order zero, gravitino antifield at order one | none |
| 2 | Three-form at order zero | none |
| 3 | Three-form at order zero | none |

For example the first input admits the [previously identified tensor](../../../../notes/reviews/2026-12-13-walker.md#what-the-bosonic-comparison-fixes) in the gravitino antifield, with the antiholomorphic polarization tensored with the three-vector dual to the wedge of the two holomorphic covectors. An equation in the gravitino coordinate on this input would require coordinate charge $-7$, whose only type is a single lower index times the vacuum. Its weight cannot equal that of the two distinct lower indices and the third, distinct upper index. The table therefore excludes even a contribution from the antifield to the linearized supersymmetry equation. The elliptic test excludes the potential metric output. The necessary conditions suffice for these exclusions and do not assert that every allowed admixture extends to a chain map.

## The polarized action

The quadratic action paired with a quadratic correction to the map contributes zero by the linearized equations on each incident wave. This is the polarized chain rule, after integration by parts at zero total momentum. The flat background is stationary, so the third derivative of the map is also immaterial.

Only the first input can carry an antifield. A cubic using it and the other two three-forms would require a term in the gravitino supersymmetry variation quadratic in the potential at fixed metric and constant spinor. The [two-derivative transformation (2.8)](https://arxiv.org/pdf/0810.2685#page=7) is linear in the flux there. Higher antifield terms cannot contribute. Among the purely bosonic terms the flux kinetic action is quadratic at fixed metric. This leaves
$$
 -\frac16\int C\wedge dC\wedge dC .
$$
The three displayed blocks of antiholomorphic and real legs have even degree. Their order $3,t,4,5,1,2$ gives ten inversions relative to the fixed volume. The holomorphic order for the first undifferentiated input is $1,2,3,4,5$. All six polarizations give $+1$, as [checked directly](cubic.json). The cubic coefficient is therefore $-a^3$. The twisted potential cubic on the same modes gives $+g$ by the [ordered convention](calibration.md). This proves the stated relation. In combination with a compatible compact calibration and the same volume and phase it gives the ratio in the phase calculation. It does not prove the existence of a local comparison satisfying these assumptions.

~~~sh
python -B cubic.py | cmp - cubic.json
~~~

[Replay](cubic.py) · [Receipt](cubic.json)
