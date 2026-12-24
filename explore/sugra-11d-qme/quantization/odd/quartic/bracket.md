# The strict bracket and its multiplication

Write $L_m$ for divergence-free vector fields of Taylor order $m$ and $\mathfrak n=\bigoplus_{m\ge2}L_m$ for the strict vector algebra. In its cohomology with trivial coefficients a subscript is the vector excess. Put $X=L_2^*$, $Y=L_3^*$ and let $B:Y\to\Lambda^2 X$ be the transpose of the bracket. At excess equal to cohomological degree $j$ the only inputs are quadratic. In a boundary exactly one slot was cubic. Thus for the [bracket kernels](../quartic.md#strict-vector-orders)
$$
 H^j(\mathfrak n)_j=K_j^*,\qquad
 \bigoplus_{j\ge0}K_j^*=\Lambda X/(BY).
$$
This description requires no assertion about cohomology off this diagonal.

## Highest components

Use the spatial derivative representation $E$ of dimension five. In a wave with momentum $p$ and polarization $u$, the coefficients on $L_m$ are homogeneous of degree $m$ in $p$, linear in $u$, modulo $p(u)$. Their character is
$$
 L_m^*=\operatorname{Sym}^mE\otimes E^*-\operatorname{Sym}^{m-1}E
$$
in the representation ring. For the ordered basis $(e_i)^a$ with dual $(e^i)_a$ write $p_i=p_a(e_i)^a$ and $u^i=(e^i)_a u^a$. Use coordinate labels $0,\ldots,4$ here. Eliminate $u^0p_0$ by $p_a u^a=0$. This gives $70$ coordinates on $X$ and $160$ on $Y$.

For a highest weight $\nu$ let $V_\nu$ denote the irreducible representation with that weight. A highest tensor in $V_\nu\otimes W$ is determined by the coefficient of the highest vector in the first factor. Indeed the highest occupied weight of the first factor must be killed by all raising operators there if all higher coefficients are zero. We call this coefficient the leading component.

Write $\epsilon_i$ for a unit weight in coordinate $i$. For a highest tensor $b$ of weight $\nu$, the Pieri step of adding $\epsilon_i$ has coefficient $b_i=b$ on $e_i$, and in decreasing order of $j<i$ its coefficient on $e_j$ is
$$
 b_j=-\frac{1}{\nu_j-\nu_i+i-j-1}
 \sum_{\substack{j<k\le i\\\mathrm{basis\ directions}}} E_{kj} b_k .
$$
Here $E_{kj}$ sends the $j$th basis vector to the $k$th and kills the others. Commuting $E_{\ell,\ell+1}$ through the sum gives
$E_{\ell,\ell+1}b_j=-\delta_{\ell j}b_{j+1}$.
The diagonal term is the eigenvalue on $b_{j+1}$ of $E_{jj}-E_{j+1,j+1}$, and the terms with $k>j+1$ give the preceding recursion. For the dual step subtract $\epsilon_i$, start at $e^i$ and for $j>i$ take
$$
 b_j=\frac{1}{\nu_i-\nu_j+j-i-1}
 \sum_{\substack{i\le k<j\\\mathrm{basis\ directions}}} E_{jk} b_k .
$$
This follows by reversing the order of the directions and taking the negative transpose. Only dominant steps are used, so all denominators are positive.

After several steps the projection to the original leading component discards every lowering acting on the original $V_\nu$. It is enough to apply the displayed recursion to the appended slots alone. For $X$ append a dual and two ordinary slots, symmetrize the last two by multiplication and impose $p(u)=0$. For a marked $L_m^*$ append a horizontal strip of $m$ ordinary slots in decreasing order of their row labels, then a dual slot. For the horizontal strip alone the leading component is the corresponding momentum monomial, since no previously appended row can be lowered. In the presence of an earlier appended factor the lowerings on it are retained. The [quadratic calculation](algebra.py) checks each multiplicity by multiplying the character by the Weyl numerator and sorting shifted weights with sign. The [marked calculation](active.py) checks it by Pieri before and after removal of the trace.

## Multiplication and the relations

A branching channel means one independent highest embedding $V_\mu\to V_\nu\otimes X$ selected by the preceding procedure. Two successive channels give a basis of the highest tensors in $V_\nu\otimes X\otimes X$. Take their leading components, project the last two factors to $\Lambda^2X$, then divide by $BY$. To compute $B$ on waves $(p,u),(q,v)$ substitute
$$
              (p+q,\ q(u)v-p(v)u)
$$
and retain bidegree $(2,2)$ in $(p,q)$. In the exterior product this replaces $u^i p_jp_kp_l$ by the sum over the three choices of one momentum slot, say the first, of
$$
 \sum_{\substack{s\in\{0,\ldots,4\}\\\mathrm{basis\ directions}}}
            (u^s p_kp_l)\wedge(u^i p_s p_j).
$$
The slot multiplicities are retained. The $160$ images are independent.

For a fixed output weight $\mu$, the candidate generators in degree $j$ are the multiplicities in $K_{j-1}^*\otimes X$. For every summand $V_\nu$ in $K_{j-2}^*$ find the kernel of the two-step projection just described, and apply the known multiplication into $K_{j-1}^*$ on the first step of each relation. These are all relations because
$$
 K_j^*=\frac{K_{j-1}^*\otimes X}
 {\operatorname{im}\big(K_{j-2}^*\otimes
              \ker(X\otimes X\longrightarrow\Lambda^2 X/BY)\big)} .
$$
In the tensor algebra all relations except those in the last two positions have already been imposed. Each kernel dimension is checked against the character of $\Lambda^2X-Y$. Keep first row at most $12-j$, since a further multiplication can decrease that row by at most one. In degree seven keep the types pairing with the four forms.

The [rational verification](algebra.py) repeats the quotient in rational arithmetic. It selects independent rows using a minor modulo $1009$, solves exactly on those rows and tests every solution against every original row. Free coordinates give the identity matrix. Full column rank follows immediately when there are no free coordinates. All multiplication matrices reduce to the modular ones. The [record](bracket.log) gives the following dimensions after pairing with the form coefficients.

| Degree | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| Quadratic cohomology | 1 | 130 | 1666 | 7862 | 13362 |

The last number exceeds the positive part $13291$ of the [signed calculation](../quartic.md#dimensions-before-transport) by $71$. Both cohomologies occur in the following types. The form multiplicity is in the last column.

| Vector highest weight | $H^6_7$ | $H^7_7$ | Forms |
|---|---:|---:|---:|
| $(5,2,1,1,-2)$ | 3 | 1 | 3 |
| $(5,3,1,0,-2)$ | 1 | 7 | 14 |
| $(5,3,1,1,-3)$ | 3 | 4 | 18 |

The [degree-five calculation](../../wall/paths/four-spin/fifth.md) supplies all lower corrections. Hence the paired dimension of $H^6_7$ is $118+3+14+3\cdot18=189$.

## The full exterior powers

Omitting $BY$ gives multiplication on the full exterior powers. An independent computation uses $M_j:\Lambda^{j-1}X\otimes X\to\Lambda^jX$ and its exterior coproduct $C_j$ that puts one letter last with the exterior sign. For the interchange $\tau$ of the last two letters,
$$
 C_j M_j=1-(M_{j-1}\otimes1)(1\otimes\tau)(C_{j-1}\otimes1),
 \qquad M_j C_j=j.
$$
This follows by separating the last letter from the other choices. The [recursion](coproduct.py) computes the interchange in the same two-step basis before imposing either relation. Row reduction of $C_jM_j$ gives $M_j$ with identity pivot columns. Taking precisely these columns of $C_jM_j$ gives $C_j$. The code checks the second identity and the commuting quotient maps to $K_j^*$. The projector $C_j M_j/j$ has integral coefficients localized at $1009$ in these bases, so its rank is unchanged by reduction. Equivalently the corresponding summands are obtained by antisymmetrization on $j$ slots. All tensor representations used here can be made polynomial by replacing each dual by the fourth exterior power and removing its determinant. The resulting tensor degrees are below $1009$, so the Young projectors split over that localization.

For one cubic at six cochain slots the outgoing map on $\Lambda^5 X\otimes Y$ first inserts $B$ and then alternates. The [one-cubic computation](cubic.py) uses the coproduct test at degree seven. The required rank is the multiplicity in $\Lambda^7 X$ minus that in $K_7^*$. Even the selected rows reach this rank in every needed type, so the modular nullspaces lift. For one cubic at five slots the [same test](cup.py) in degree six uses ordinary multiplication.
