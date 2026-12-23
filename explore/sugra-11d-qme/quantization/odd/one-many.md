# All lengths in the minimal exterior count

Keep the [rank-one support](one-image.md), principal weight twenty and ordinary degree fifteen. On the open $X$ of ternary cubics with three independent derivatives write $H^{15}_{\min}(X)$ for the quotient complex of that calculation with exterior count $s=d-10$ in ordinary degree $d$, now retaining **all** lengths. Then
$$
                             H^{15}(X)\longrightarrow H^{15}_{\min}(X)
                    \quad\text{is zero}.
 \tag{1}
$$
Here the target denotes the cohomology of the quotient complex. The argument uses equations on full cocycles for the earliest lengths.

## Counting slots

After the [four translations](one-image.md#the-four-translation-equations) there is one exterior degree left. With a shear its scalar coefficient has $k$ ordinary potential slots of degrees $n_i\ge4$. With a positive vector of cost $n_i-3$ count it in place of one such slot. There is no other possibility since the first sheaf cohomology of the scalar coefficient bundles vanishes. In the scalar row let $f$ count the linear excesses, $b$ the quadratic excesses and $a$ the cubic degree. The cost, length and central conditions give
$$
 \begin{aligned}
           b&=5-\sum_{i\ {\rm slots}}(n_i-3)-2f,
           & \sigma&=4+k-f-b,\\
           3a+\sum_{i\ {\rm slots}}n_i-2b-f&=29 .
 \end{aligned}
$$
The associated vector row has the same $f,b,\sigma$. The preserving equation inserts its variation in place of the corresponding potential. In particular a candidate with zero scalar coefficient is included. These conditions leave $3,9,8,5,2,1$ profiles at $k=0,1,2,3,4,5$ respectively.

* For $k=0$ the three possibilities $f=0,1,2$ have lengths $-1,0,1$. Their $21,21,4$ directions are removed respectively by the [cubic derivative](one-leading.md), the [first linear excess](one-first.md) and the [two-excess calculation](one-last.md). The coupling to the next lengths is essential here.
* For $k=1$ the [initial quartic](one-penta.md), [length two](one-fifth.md) and [single-slot calculation](one-single.md) treat the nine profiles, including positive vectors with no ordinary potential.
* For $k=2$ the [first pair](one-double.md) and [seven further pairs](one-pair.md) suffice. In particular there is no remaining leading length below five.

It remains to exclude the following eight profiles at leading length. In the slots column each digit specifies one degree. The last column is ordered by the distinct slot degrees.

| $\sigma$ | slots | $f$ | $a$ | $b$ | derivative dimension and rank | highest radial dimensions |
|---:|---|---:|---:|---:|---:|---|
| 5 | 444 | 0 | 7 | 2 | 433 | 22 |
| 6 | 444 | 1 | 6 | 0 | 31 | 2 |
| 6 | 445 | 0 | 6 | 1 | 211 | 8, 0 |
| 7 | 446 | 0 | 5 | 0 | 10 | 1, 0 |
| 7 | 455 | 0 | 5 | 0 | 14 | 1, 0 |
| 7 | 4444 | 0 | 5 | 1 | 106 | 15 |
| 8 | 4445 | 0 | 4 | 0 | 21 | 3, 0 |
| 9 | 44444 | 0 | 3 | 0 | 5 | 3 |

## Polarized preserving equations

Use the [two-slot equations (2)](one-pair.md#one-calculation-for-seven-profiles) for each choice of slots $i,j$, keeping all other arguments fixed. Polarize symmetrically in slots of equal degree. Equivalently, divide the coefficient with one degree-$n$ potential replaced by a vector by the original multiplicity of $n$. The two insertion orders on distinct slots then have the same factor, including for two equal degrees. The translation projection and the gluing of the one-vector term work as in [the quartic pair](one-double.md#two-quartic-inputs-in-rank-one).

Restore $Q_0$ and all omitted pure tests. Write $k_n$ for the number of slots of degree $n$ and set
$$
         E=B'_{a,b}\otimes
                 \bigotimes_{n\ {\rm distinct\ degrees}}
                     \operatorname{Sym}^{k_n}(\operatorname{Sym}^n W)
                         \otimes\operatorname{Sym}^f Y^* .
$$
In the [divergence sequence](one-single.md#the-traceless-equations) for slot $i$ include the other full test factors with their remaining multiplicities. As in that sequence, $H^0(M_i)=0$ at weight eight in the $SL(Y)$ scalars. Also
$$
                H^1(E)=H^1(D_i)=0 .
$$
Indeed the full test factors are $GL(W)$ modules. The [first shear cohomology](one-image.md#a-four-dimensional-character-calculation) for a full module cannot pair with $\operatorname{Sym}^f Y^*$, since the last two three-variable entries differ. The shifted second cohomology would require $(7+f,8,8,8)$ at quadratic degree $b-1$. In every row either $f=0$ or $b=0$.

Consequently the scalar shear cocycle is $d_{\mathfrak n}F$ in $E$, and its insertion on every field $Z$ satisfying $Zz=\operatorname{div}Z=0$ agrees at the primitive level with the corresponding vector coefficient. Since the latter is independent of $Q_0$ on these fields, the weight-five invariant $h=\partial_{Q_0}F$ satisfies
$$
                         h(ZQ,P_2,\ldots,P_k)=0
$$
in the first, quartic, slot. Here $P_2,\ldots,P_k$ are arbitrary potentials of the remaining degrees. The [ranks](one-many.log) in the derivative column force $h=0$.

In a distinguished slot of degree $n$ the remaining difference of the primitive insertion and the vector coefficient factors through $Zz$. For $Z_r z=z^{n-2-3r}\mathcal R^r$ with $\mathcal R=x^2/2+Q$, denote this difference by $p_{n,r}$ with the other arguments suppressed. The [moving-field calculation](one-single.md#differentiating-the-radial-fields) gives
$$
    \partial_{Q_0}p_{n,r}=r p_{n,r-1}\quad(r\ge1),\qquad
    \partial_{Q_0}p_{n,0}=(n+1)F(\ldots,z^n,\ldots).
$$
The last column counts the possible $p_{n,r}$ at $r=\lfloor(n-2)/3\rfloor$. The only nonzero dimensions occur for $n=4$, where $r=0$. Use the two-vector equation with $Zz=z^2$ in that slot and $Z'z=\operatorname{div}Z'=0$ in a second slot. The difference in the second slot vanishes on $Z'$ by the divergence calculation. Thus
$$
                         p_{4,0}(Z'Q,P_3,\ldots,P_k)=0 .
$$
Take a second quartic wherever available, and a fifth-degree slot for $455$. These tests have ranks $22,2,8,1,1,15,3,3$ in table order. This kills every highest difference. The recurrence removes the lower ones and gives $F(\ldots,z^n,\ldots)=0$ in every slot. Hence $F$ belongs to the original coefficient module and removes the scalar and all vector terms simultaneously. The length filtration is finite, so this proves (1).

## Replay

The [integer calculation](one-many.py) counts the invariant derivative in $E$ at cubic degree $a-1$ and weight five. The radial count uses degree $a+1+r$, weight $11-n+3r$ and removes one slot of degree $n$. At weight $w$ take the multiplicity of $(7+f,7,7,w)$ in the full module minus that of $(7+f,7,7,w+2)$ at one fewer quadratic dual. To tensor by the symmetric power for each distinct degree, use its weight multiplicities. For a target $\lambda$ and factor weight $\nu$ sort $\lambda+(3,2,1,0)-\nu$ in decreasing order, omitting repetitions. Subtract $(3,2,1,0)$ again and take the multiplicity in the remaining tensor product with the permutation sign. This is Weyl alternation.

The [evaluation code](one-many.cpp) reuses the [two-slot interpolation](one-pair.md#replay) at the same liftable pentahedral points. Use seven determinants, $b$ quadratic pairings and $f$ free linear outputs evaluated on $z_3\partial_0-z_0\partial_3$. The derivative uses $a-1$ cubic copies, all the test legs and two marked $z$ legs. The radial test removes one quartic and uses $a+1$ cubic copies with no marked $z$. Sum all permutations of equal-degree slots. In the five-term expansion of each cubic, a repetition of colours inside one determinant gives zero. Test the additional slots on independent pure powers. For the varying quartic recover the values on $ZQ$ by the 35-point interpolation and the 26-dimensional trace projection. For the remaining pair of fifth powers use the degree-five coefficient extraction from the same code. Full ranks modulo either prime give lower bounds in characteristic zero, meeting the character bounds.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-many.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-many.cpp -o "$out/many"
        "$out/many"
    done
} | cmp - one-many.log
~~~
