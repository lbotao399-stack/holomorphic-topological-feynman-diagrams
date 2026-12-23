# The two lower equations on the regular frame

Use the [common solution through order six](../../frame-insertion.md) at unit cubic coupling and the [regular two-parameter frame](puncture.md). The part of the seventh residual containing the degree-nine generator is zero by the global insertion calculation. After projection off the closed generators of degrees seven and nine, the degree-five coefficient can be produced by **one first variation of a closed scalar class at weight 45**. Its only necessary input test is at exterior count nine. In particular the fifth interaction introduces no separate second variation into this test. The change of the sixth interaction is essential.

## Both terms of the degree-five coefficient

Keep the [physical quotient equation](physical.md#keeping-the-lower-interactions) through $\epsilon^2$, with
$$
 D=Q+\epsilon V_J+\epsilon^2 V_K,\qquad
 D(A+\epsilon B+\epsilon^2 C)=\epsilon^2 R_7
$$
in the quotient of absolute by relative cochains. Here $\epsilon$ has degree $-2$ and weight $-10$, $Q$ is the classical differential, and $V_J,V_K$ are the first two Hamiltonian variations. Apply the [joint supported comparison](physical.md#the-two-coefficients-needed-on-the-regular-frame). Project off $e'_7,e'_9$ in the horizontal model. These are independent closed exterior generators also with the varied connections.

Keep the coefficient of $e'_5$ with that letter on the right. This includes **both** terms, with and without $e_3$. Its complex is the absolute complex adjoining just $e_3$, shifted by five. Indeed the relative subcomplex has neither letter. Differentiating $e'_5$ removes it, and no term creates it. In particular it would not suffice to keep the coefficient of $e_3 e'_5$ alone. The [radial calculation](radial.md#eliminating-the-first-transgression) with
$$
    D e_3=s+8\Omega_s(\epsilon)^2
$$
computes this coefficient complex by the inclusion of $e_3\kappa C_{\rm scalar}$, with the varied $\kappa$ and the corresponding root $\sigma$. Here $C_{\rm scalar}$ denotes the scalar complex of [the translation calculation](pairs.md), before the translation quotient. The multiplier is still a unit times $s-\sigma$ over $\mathbb C[\epsilon]/(\epsilon^3)$. The zeroth-order root is nilpotent and the ideal $(\epsilon)$ is nilpotent, so its varied root is nilpotent as well. The same finite sums prove the inclusion is a quasi-isomorphism. All these steps precede any attempt to correct $e'_5$ by a primitive of the cube.

Write $D_0^\sigma,D_1^\sigma,D_2^\sigma$ for the successive coefficients of the scalar differential after this substitution, including the variation of $\sigma$. With a common suspension sign the coefficient equation becomes
$$
 \begin{aligned}
 D_0^\sigma A&=0,\\
 D_0^\sigma B&=-D_1^\sigma A,\\
 [R_7]_{e'_5}&=[D_1^\sigma B+D_2^\sigma A] .
 \end{aligned}                                                     \tag{1}
$$
Here $A,B$ now stand for the two scalar inputs, and the right side in the last line denotes scalar cohomology. The inclusion on that line is undeformed since the right side was multiplied by $\epsilon^2$. The triangular correction of the [degree-five generator](cube.md) does not change its coefficient.

At ordinary degree $d$, principal weight $5T$ and no remaining group factors, the scalar excess is $E=5T-d+7$. Thus the argument $h=E-4T+5$ in [the normalized matrices](pairs.md#weight-bounds-and-filtrations) is $T+12-d$. The degrees and weights in (1) are
$$
 \begin{array}{c|rrr}
 &d&T&h\\ \hline
 A&13&7&6\\
 B&15&9&6\\
 [R_7]_{e'_5}&18&11&5 .
 \end{array}
$$
In particular $A$ is exact by the ranks below. If $A=D_0^\sigma H$, subtract the full differential of $H$ in (1). The new second input is closed and the change to the last expression is
$$
 \begin{aligned}
 B'&=B-D_1^\sigma H,\qquad D_0^\sigma B'=0,\\
 D_1^\sigma B'-(D_1^\sigma B+D_2^\sigma A)
    &=-\big((D_1^\sigma)^2+D_2^\sigma D_0^\sigma\big)H
      =D_0^\sigma D_2^\sigma H .
 \end{aligned}
$$
Consequently only the class of $B'$ is needed. There is no assumption that one can change the global fifth interaction by this local operation.

## The degree-seven input

The second [projected bulk equation](../../mixed-physical.md#passage-to-the-regular-frame) for group degree seven starts at the closed cochain lifting $\Delta_7 I_6$, since $\Delta_7 I_5=0$. Its ordinary degree is thirteen at $T=9$. After any further frame operation in degree five, seven or nine the degree is at most eight. All the corresponding global supported groups vanish. Indeed at weight $45$ the absolute puncture vanishes. In the [low-degree translation argument](../../origin/toric.md#lower-global-groups-at-weight-fifty-five), up to four nontranslation slots cannot supply determinant exponent $(9+w)/2>w$ for $w$ form slots, and five or more such slots require all five translations. The linear-field filtration preserves this vanishing in degrees at most eight. Thus on restriction the [simultaneous kernel](cube.md#detection-by-group-insertions) contains the whole input class, which can be represented in the scalar summand with $h=8$. If this class vanishes, so does the degree-seven coefficient of the residual by its single variation. This argument uses the absolute comparison only for a closed input.

## Finite ranks

For $h=6$ the exterior count $n$ is one modulo four by (9) of the translation quotient. At one the only possible prefix is $xF_1 lG$. All exterior second indices are zero and $L\ge0$, contradicting $m-L=(2T-5+h+n)/4>0$. At $h=8$ the count is three modulo four. Put $M=(2T-5+h+n)/4$. The [cost bound](ranks.md#finite-ranges) on the exterior indices is $T+n+2M-1$. For $h=6$ at count seventeen it is at most $43$, below the cost $45$ of fifteen distinct nontranslation letters. For $h=8$ at count nineteen the upper bound is $47$, below the cost $55$ of seventeen such letters. Later letters cost at least four each while the bound grows by $3/2$ per letter. In all matrices below the adjacent spaces also satisfy $-20\le L\le20$ and $p\le40$ by the same bounds.

The [two successive reductions](seventh-transfer.md) give these lower bounds on consecutive ranks modulo $251$. Each pair exhausts its middle dimension.

| $T$ | $h$ | $n$ | Middle | Incoming | Outgoing |
|---:|---:|---:|---:|---:|---:|
| 7 | 6 | 5 | 142229 | 36327 | 105902 |
| 7 | 6 | 9 | 536474 | 406815 | 129659 |
| 7 | 6 | 13 | 801 | 799 | 2 |
| 9 | 6 | 5 | 582179 | 131632 | 450547 |
| 9 | 6 | 13 | 45993 | 44881 | 1112 |
| 9 | 8 | 3 | 20888 | 1211 | 19677 |
| 9 | 8 | 15 | 523 | 523 | 0 |

The undeformed substituted differential has leading part the ordinary scalar differential at exterior increment one. The rest has increment at least five. In the finite filtration remove an exact leading term by subtracting the entire substituted differential of its primitive. This proves the vanishing for $A$ and shows that the only possible leading count for $B'$ is nine. At $h=8$ the two middle counts are seven and eleven. A zero leading class can be removed also in (1), retaining the induced change of the right side as an ordinary boundary.

Run `bash test_lower.sh | cmp - test_lower.log` for the [full intervals](test_lower.log) and `bash seventh-test.sh | cmp - seventh-test.log` for the [independent elimination checks](seventh-test.log).
