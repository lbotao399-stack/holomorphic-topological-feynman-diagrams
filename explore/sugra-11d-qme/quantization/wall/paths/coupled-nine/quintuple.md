# One quintuple with three vector arguments

At determinant nine a single exterior quintuple at a point supplies the full volume. Removing it leaves determinant eight with no additional mark. For $s$ copies of the closed two-form $D$ and $r$ copies of the closed fourth trace $C_4$ we obtain
$$
          H^3(\nabla)=0,\qquad
                     (s,r)=(6,0),(4,1),(2,2),(0,3),
$$
at weight $40+j$ in vector degree $j$. The first case is the [unmarked point calculation](../marked-nine/). This assertion removes a closed coefficient after reducing to the single exterior quintuple. It makes no assumption that the higher open paths vanish automatically.

## Four two-forms

Use the [one-fourth-trace argument](two.md) with $s=4$ and no mark. The vector substitution leaves determinant seven and the Taylor bound becomes $d+1\le8+3$, so $d\le10$.

In the [rank-four calculation](open.md) the two equations on the stabilizer become
$$
       t-u=7+v,\qquad 8+m+t+s'-h=36+h+v,\qquad
                         m+s'=21+2h-u.
$$
The coefficient type is contained in $\operatorname{Sym}^m E\otimes\Lambda^{1-u}E$. This is a summand of the already tested coefficient at horizontal mark degree two, since $\Lambda^2 E$ contains the trivial symplectic representation. Its value of $m+s'$ is identical. Thus the open ranks apply, including absence of the scalar invariant for the linear-field class.

On the rank-two support use the notation of [the leading tensor](two.md#the-leading-tensor). Now $a=x_U=0$ and
$$
 \begin{aligned}
 k&=3n-b+c, & M&=9+2n-b+c-R,\\
 L&=7-4+M-(k+3)=9-n-R, & A_2&=L+y_2 .
 \end{aligned}
$$
In the companion weight replace $64-25$ by $56-20$. The base after the same resonance division is
$$
     9+k+b-c+y_2+3R-4\ell-A_2-(56-20)-12\mathbf1_{R>\ell}
                   =-4(L+\ell)-12\mathbf1_{R>\ell}.
$$
Thus $0\le n\le9$. All weights at most $-8$ were covered by the previous angular test. Weight $-4$ has $n=8,9$. Only $n=8$ is additional. Weight zero has $n=9$, $R=\ell=0$, so the first power of the quadratic shear applies. The [extra rows](poles.log) at both primes are

| $n$ | Base | Sectors | Columns | Angular rank | Joint rank |
|---:|---:|---:|---:|---:|---:|
| 8 | $-4$ | 22 | 325 | 325 | 325 |
| 9 | $0$ | 22 | 583 | 578 | 583 |

This removes the entire degree-three support as before.

## Two two-forms

The two fourth traces give two unrestricted divergence-free vector jets $Y$, leaving determinant six. The four momentum strips of those fields and the two potentials, with two further covectors, exclude a degree-zero invariant. Use the relative complex. The [four-momentum test](../pure-nine/#two-and-three-insertions) with three distinguished quadratics now uses two symmetric vector rows and two symmetric potential rows. There is no mark. The vector orders are unrestricted, so the two primitives extend by the distinguished placements with no ambiguity. The [replay](replay.log) with `FOUR_FORM_MARK=0` gives

| Triple restriction | Two-quadratic primitive | Cubic-quadratic primitive | Integer shear rank | Independent incoming | Joint rank |
|---:|---:|---:|---:|---:|---:|
| 3174 | 12 | 552 | 152 | 401 | 3174 |

The completing-row shears and bracket tests therefore remove the triple restriction. The calculation includes the one-form correction on both potential rows and the gradient equations, as in the [other two tests](README.md#four-vectors-and-four-fourth-traces).

For the [double restriction](../seven-transport/nine-current.md#two-quadratic-insertions) there is one ordinary positive vector with Taylor order at least three. Take this as row five, with the two $Y$ slots and both potentials as spectators in the leading system. Its ordinary weight before insertions satisfies $4=6-2\le d\le6+2=8$. The two primitive arrays have orders at least $6-2-2=2$ and $6-2-3=1$ on that positive vector. They are polynomial since even with the cubic, the inverse determinant cost is at most five. The linear-slot test applies and the resulting cubic value on four momenta vanishes because $3+2<6$. The two bracket tests then give the cubic placement and remove the double restriction. Symmetrization is only within the $Y$ and potential pairs separately.

Finally freeze one potential at its highest order in the [single restriction](../seven-transport/#removing-the-single-contraction), keeping the other potential, both $Y$ fields and two positive vectors. The active positive vector has order at least three and $2\le d\le6+3=9$. The single-insertion proof descends through the frozen orders with the gradient conditions retained, exactly as in [the three-fourth-trace calculation](three.md#extension-and-lower-restrictions). The potential correction has one derivative and leaves the Hessian pole test unchanged. The [constant-field argument](../eight-transport/descent.md#the-last-contraction) on the other positive vector involves only the active vector at lowest active order. Thus after alternation the primitive vanishes through cubic order on both positive vectors. Its differential removes the last restriction.

## No two-forms

Three unrestricted $Y$ slots leave determinant five. Degree zero is empty by width. On two quadratic arguments the one ordinary positive vector and three $Y$ fields supply four momentum strips, while $2+2<5$ in the missing direction. Thus the double restriction is zero. For the single restriction take one of the two positive vectors as the active row among the five momenta. The ordinary weight ranges from five to nine, and the same test gives the primitive without a frozen order. In fact fixing either positive vector to order at most three leaves only four momentum strips and fewer than five additional lower labels, so this primitive automatically has the needed low-order vanishing. Alternation on the positive vectors, symmetry on the unrestricted fields and generation by linear and quadratic fields prove the assertion.

Run `bash replay.sh | cmp - replay.log` and `python3 -IB poles.py | cmp - poles.log` for the new ranks. The latter requires NumPy and python-flint.
