# Removing the lower restrictions at determinant order nine

Use the [relative point complex](README.md#relative-representatives-and-the-contraction-equations) and a linear tensor coefficient tested by determinant exponent $n$ and auxiliary vectors of Young symmetry $\lambda-(n^5)$. An invariant closed cochain vanishing on three quadratic insertions is exact in both cases below.

| Vector degree | Additional argument | $\lambda$ |
|---:|---|---|
| 7 | None | $(7,7,7,4,4)$ |
| 6 | One closed two-form with full Lie action | $(7,7,7,5,5)$ or $(8,6,6,6,5)$ |

Write $s=0,1$ for the respective current counts. Thus $n=4+s$. Test the current by $p\wedge\varepsilon$ with potential $\varepsilon$ modulo $p$.

## Two quadratic insertions

For the double restriction $G(X,Y)$ there are five ordinary momenta. Place the potential, if present, at row four. Each ordinary vector has order at least three by the hypotheses, so the compatibility identity on the kernel of the three-field bracket sum extends to full jets. Use the [ordered filtration](README.md#ordered-five-momentum-calculation) on row five. The potential action lowers the order in row four, and a matrix unit replacing a fifth lower label in the potential increases the input fifth weight. Thus the same leading equations apply with fifth order $m\ge3$ and
$$
                       4=n-s\le d\le\lambda_1+4\le12 .
$$
The [truncated double test](../eight-transport/descent.md#one-frozen-taylor-field) covers this range. At $d=4$ the [ranks](../eight-transport/replay.log) satisfy $1020+4506=144+112+5270$. Lifting gives
$$
              G(X,Y)=\mathcal L_X U(Y)-\mathcal L_Y U(X)+V([X,Y]).
$$
Here the action is on all ordinary slots. On the frame, the potential costs one inverse determinant and a distinguished field costs one per lower index. Thus $U,V$ are polynomial with ordinary orders at least $n-s-2=2$ and $n-s-3=1$ respectively. They annihilate gradients by the [potential construction](../eleven-cycle/#five-independent-momenta). Alternate the ordinary vector slots.

Take a further ordinary argument to be a linear field $L$. Then $G$ and $U$ vanish on this slot. The [linear-slot test](../eight-transport/descent.md#extending-the-single-distinguished-quadratic-in-1) applies to
$$
                  U(Y)([X,L],-)-U(X)([Y,L],-)
$$
factoring through $[X,Y]$. It gives $U(Y)(Z,-)=T([Y,Z],-)$ for all quadratics $Y,Z$. By bracket surjectivity $T$ is an equivariant polynomial functional on a cubic and the remaining four slots. At four independent momenta the cubic and the potential together supply at most $3+s< n$ lower fifth indices. Hence $T=0$, including when the current is a constant two-form. This calculation uses full polynomial current symbols, so specialization to any Taylor coefficient is valid.

Now $U$ extends by alternating the distinguished quadratic placement. After subtracting its boundary, the double restriction factors through $[X,Y]$. The [two bracket ranks](README.md#removing-the-double-contraction) $11200,12880$ give zero on a third quadratic and antisymmetry on any two cubics. The cubic primitive removes $G$.

## One quadratic insertion

For the single restriction $F(X)$ freeze the top Taylor order of the potential if present, or of the sixth vector otherwise. On the five moving vectors use the [single-insertion test and pole argument](README.md#removing-the-single-contraction) with fifth order at least three and $2\le d\le\lambda_1+5\le13$. In the current case work within the finite tensor space annihilating gradients at each frozen order. The leading test uses only its weight spaces. The pole argument involves only the five vector momenta, and the full current action lowers the frozen order by one. A degree-zero potential symbol annihilating gradients is zero. Descending in order gives $\mathcal L_X T=F(X)$ on full jets with fifth vector order at least four.

Before alternation apply the [constant-field test](../eight-transport/descent.md#the-last-contraction) on every other vector slot. At the lowest fifth order only the action on that vector at row five contributes, so the current is a spectator. Linearity in the constant slot forces the restriction to vanish. Alternate over the ordinary vectors and test the identity on a constant, a linear and a quadratic slot successively. The primitive vanishes on all vector orders through three. Its boundary removes $F$, and generation by linear and quadratic fields finishes the proof.
