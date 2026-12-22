# The reflection-odd restriction at determinant order eight

Let $H$ be an integrated cocycle of total degree twenty for the gauge and transport differentials on positive $\mathfrak{so}_{16}$ jets, at derivative weight $40+h$ in vector degree $h$. Assume $H$ is invariant under the connected colour group and odd under an orthogonal reflection. Modulo a total boundary its components through $h=5$ vanish. At $h=6$ its Cartan restriction, modulo vector boundaries, has colour types contained in
$$
                       (5,4,4,1),\qquad (5,5,2,2).                 \tag{1}
$$
In particular neither type has all rows even. We need no claim about the vector cohomology at six.

## The sign character resolution

Use the [path resolution](README.md) with the determinant character of the orthogonal group in place of the scalar colour module. Over the polynomial ring of Gram entries the free generators are indexed by odd positive integers $s$, and partitions $\alpha$ of $t$ of length at most $s$. The **transposed** shape and resolution degree are
$$
 \lambda^\top=(15+s+\alpha_1,\ldots,15+s+\alpha_s,\alpha^\top),
               \qquad i=\binom{s}{2}+t .
$$
This follows from [Sam, Snowden and Weyman, (4.2), §4.4 and Theorem 4.4](https://arxiv.org/abs/1209.3509). To see the parameters, the transposed column of length sixteen has shifted sequence $(8,-9,-10,\ldots)$ in the type-D rule there. Every dominant element in the orbit comes from choosing an odd number $s$ of the absolute values $8+j$, $j\ge0$, making them positive and sorting in descending order. Write the chosen indices as $0\le j_1<\cdots<j_s$. Then $\alpha_{s+1-k}=j_k-(k-1)$ for $1\le k\le s$. Subtracting the shift gives the stated diagram. The length is the sum of the chosen indices. Indeed each positive entry of magnitude $8+j$ crosses precisely the $j$ smaller magnitudes in the sum-root count. There are no ordinary inversions in the sorted sequence.

Project onto the skew matrix slots and use the same positive gauge differential as on paths. Each closed cycle gives a two-form or four-form current. If their counts are $r_2,r_4$ put $r=r_2+r_4$ and $q_c=2r_2+4r_4$. With path excess $e$ the effective gauge degree is
$$
                         q=8s+e+q_c .
$$
Only $s=1$ occurs through degree twenty. Thus the transposed shape is $(16+t,1^t)$. Evaluate it on one even head and one odd tail, retaining the highest type. The head-head paths are odd in length and exterior as factors. Tail-tail paths are even in length. Mixed singleton paths commute and give a single symmetric strip in the five-dimensional space $E$ of first-derivative symbols.

Let $a,b,c$ count head-head paths of lengths one, three, five respectively, $v,w$ tail-tail paths of lengths two, four, and $m$ all nonsingleton mixed paths. These are scalar counts. Since the head excess is eight,
$$
 \begin{aligned}
 a+b+c&=8+v+w,\qquad a\le5,\\
 12-h-q_c=e&\ge 2b+4c+v+3w+m
             =16-2a+2c+3v+5w+m .
 \end{aligned}
$$
In particular $q\ge14$. Equality requires five head-head singletons, three head-head triples and no other paths except mixed singletons. Before the one mixed singleton strip and the $r$ current derivative strips, the width of the gauge representation is bounded above by
$$
 \begin{aligned}
 W&=1+b+c+v+w+m+r\\
  &=9-a+2v+2w+m+r\\
  &\le10-h-r-v-3w-2c-2r_4 .
 \end{aligned}                                                       \tag{2}
$$
Here the head-head singletons together give one exterior column. Each remaining path and each current contributes at most one column.

## Testing the integrated gauge page

The [translation freeness argument](README.md#why-integration-costs-no-additional-gauge-degrees) applies unchanged. The gauge cochains now start with eight positive jets and the commutator estimate needs only derivative weight above four. At positive vector degree replace the first vector by a free skew potential, moving all its derivatives away by integration by parts. Dualize each of the remaining $h-1$ vectors as a closed four-form. The required coefficient contains $(8+h-1)^5$ as a rectangle, with two further boxes for the potential. There are $h+r$ horizontal strips and the initial width is at most $W+h-1$. If $h+r\le4$, the initial diagram must have width at least $8+h-1$. Thus $W\ge8$ is necessary. Formula (2) excludes $3\le h+r\le4$.

When $h+r=5$ the possible counts are $(h,r)=(5,0),(4,1)$. Test a second vector on a divergence-free polynomial of degree at most two. Its two possible derivative boxes beyond vector dualization increase the initial width by at most two and remove one horizontal strip. Now $W+2\le7$, so every such insertion is zero. For a vector cocycle at this page this suffices by [Cartan's identity and bracket generation](README.md#the-three-terms-in-total-degree-twenty-one). Both vector degrees are at least two, so a free potential remains available. The same test applies to the full page if other distributions of the cycles occur, since for those distributions the unrestricted coefficient was already excluded.

For $h=0$ there are $1+r$ horizontal strips with initial width at most $W$. When $r=3$ the width is too small. In the remaining cases $h+r\le2$ the following checks finish the argument.

* For $h=0,r=0$ or $h=1,r=0$ there is just one strip of length at most eight or nine respectively. The initial gauge degree in spatial boxes is $q+2v+2w+m$, since a mixed nonsingleton contributes one path beyond the head excess and a tail-tail path two. It is at most $q+6-h$, far too small for total degrees forty and forty-two respectively.
* For $h=0,r=1$ the same count gives at most twenty-four initial boxes. Two strips of length at most eight force equality. This requires $a=5$, so the initial shape contains a column of height five. Yet removing two full strips from $(8^5)$ leaves only three rows.
* For $h=0,r=2$ the width must attain eight. This requires $a=5$, $r_4=v=w=c=0$, and two mixed paths of length two. The second row must also attain eight before the three strips. Both doubletons would have to supply the same leading two-direction exterior factor. This is impossible in $\Lambda^2(\Lambda^2 E)$, since mixed doubletons have odd parity. Equivalently its only partition is $(2,1,1)$.
* For $h=1,r=1$ or $h=2,r=0$ we again need $W=8$, forcing $a=5$, $r_4=v=w=c=0$ and at least one mixed doubleton. Before two strips the third row must attain the full required width, impossible since a doubleton has height two.

At each gauge count in decreasing order remove gauge boundaries by total boundaries, whose other terms have lower gauge count. The leading class is a vector cocycle by the next cocycle identity. The tests just proved remove all terms above fourteen gauge letters.

## Fourteen gauge letters

At derivative weight $14+t$, the only possible gauge page at fourteen is bounded by
$$
        (\det E)\otimes\Lambda^3(\Lambda^3 E)\otimes\operatorname{Sym}^t E.
$$
At weight fourteen every displayed generator survives. There is no smaller effective degree and no outgoing resolution arrow from degree zero. This gives the whole bound at higher weights by graded freeness over translations. Hence upon integration each representative can be taken on fourteen first jets, moving derivatives to the six vectors. Its spatial type belongs to
$$
   (\det E)\otimes\Lambda^3(\Lambda^3 E)
      =S_{(4,3,3,3,1)}E\oplus S_{(4,4,2,2,2)}E.
$$
For instance dualize the triples and use the exterior cube of the exterior square, with shapes $(3,1,1,1)$ and $(2,2,2)$. The fourteen gauge letters are odd, so the colour type is transposed. This proves (1). Gauge boundaries vanish on Cartan arguments and a total boundary changes their class only by a vector boundary.
