# The two sixes in the eighth-order action kernel

Let $L$ be the free Lie algebra on the ordinary letters $V$. The map
$$
 V\otimes S_{(6,6)}L\longrightarrow S_{(6,6)}L,\qquad
 z\otimes T\longmapsto \operatorname{ad}_z T
$$
is injective on every ordinary letter type at $q=20$, and on every type with third row less than five at $q=21,22$. Here $q$ counts the actor as well as the letters in the twelve slots. In particular there is no kernel on the [two-vector](../two8.md), [one-vector or scalar](../shear8.md) supports at these three counts. This also handles an additional metric with twenty letters on the action. For fewer letters use the [earlier bounds](../action/README.md).

The support tests apply with the indicated letter counts. For two vectors remove one of the twenty labels and use an auxiliary label space of dimension at least nineteen in the [frame argument](../two8.md#four-coordinate-functions-in-degree-two). The width and vertical degree still have determinant order eight. The [enumeration](support.py) gives the following upper bounds.

| Letters | Vector degree | Types | Minimum first row | Maximum height | Types with third row at least five |
|---:|---:|---:|---:|---:|---:|
| 20 | 2 | 226 | 4 | 8 | 12 |
| 21 | 1 | 122 | 8 | 8 | 0 |
| 22 | 0 | 73 | 10 | 8 | 0 |

## The first number of nonsingletons

Put $J=[L,L]$. A slot in $J$ is called long. Work in the full slot isotype with twelve ordered positions. Project a proposed kernel tensor to its smallest nonzero number $k$ of long slots, with the others in $V$. Necessarily $1\le k\le q-13$. For any fixed set of $k$ slots the projected tensor is still killed by the action on the long slots alone, since acting on a singleton increases $k$ by one. This is also the result of evaluating the other slots on the abelianization. On the $k$ slots and the remaining singletons the types occur in complementary pairs
$$
                  \mu=(a,b),\qquad \nu=(6-b,6-a)
$$
with $a+b=k$, by the two-row rectangle rule. The $k$ long slots and the actor use $n=q-12+k$ letters. Use $H_i$ for Lie homology. The leading coefficient with long type $\mu$ thus lies in
$$
                   H_1(L;S_\mu J)\otimes S_\nu V .
$$

The [symmetric-slot argument](six.md) excludes $b=0$. It first excludes the projections with $k<6$ independently of any other type. This order will matter for $k=3$. The [nonsymmetric-slot argument](small.md) excludes $b>0$. Together they prove the assertion.

## The long words

Write $U=J/[J,J]$ with the induced action of the abelian Lie algebra $V=L/J$. Put $R=\operatorname{Sym} V$ and let $\mathfrak m$ be its positive-degree ideal. We use
$$
 0\longrightarrow U\longrightarrow V\otimes R
       \xrightarrow{\mathrm{multiplication}}\mathfrak m\longrightarrow0 .
$$
Indeed $J$ acts trivially on $R$ and the enveloping algebra of $L$ is the tensor algebra. The induced module from the trivial $J$-module is $R$. By Shapiro and the length-one free resolution of the trivial $L$-module, $H_1(J;\mathbb Q)$ is the displayed kernel. Equivalently $[v,w]$ maps to $v\otimes w-w\otimes v$ and further adjoints multiply the symmetric factor. To see the latter description directly, reduce brackets modulo $[J,J]$. The outer adjoints then commute, and Jacobi gives the Koszul relations from $\Lambda^3 V\otimes R$. The Koszul presentation of the kernel therefore surjects onto $U$, and the equal dimensions just computed make it an isomorphism.

The ideal $J$ is free Lie on any graded lift of $U$. Such lifts generate by induction on degree. The exact sequence gives its enveloping algebra the same series as the tensor algebra on $U$, since Poincaré–Birkhoff–Witt gives
$$
  \operatorname{Hilb}\mathcal U(J)
  =\frac{1}{(1-\operatorname{Hilb}V)\operatorname{Hilb}R}
  =\frac{1}{1-\operatorname{Hilb}U}.
$$
Here $\mathcal U$ denotes the enveloping algebra and each letter of $V$ has degree one. Thus the surjection is an isomorphism. Filter by at least $t$ occurrences of $U$ in Lie words. On the associated graded, $V$ acts by the indicated multiplication on each occurrence. All filtrations are finite in fixed ordinary degree.

For $i>0$,
$$
                   H_i(V;U^{\otimes t})=\Lambda^{i+2t}V
$$
with trivial action on this homology by permutations of the $t$ slots. Indeed dimension-shift twice per factor by the displayed sequence and $0\to\mathfrak m\to R\to\mathbb Q\to0$. A factor free over $R$ makes the tensor product free for the diagonal action by the antipode. The shifts are even. Alternatively, at the only possible total degree $i+2t$ the exterior power has multiplicity one in $\Lambda^iV\otimes(\Lambda^2V)^{\otimes t}$ and is symmetric in the pairs.

## Verification

Run `bash replay.sh | cmp - replay.log` with Python 3 and python-flint. The [receipt](replay.log) checks the support counts and all the small [integer ranks](pencil.py).
