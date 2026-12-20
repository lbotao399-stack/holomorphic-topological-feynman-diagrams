# Three rational Leigh–Strassler lifts

[LLC](../../../sources/LLC_main.tex), lines 628–710, rows A36 and B102 of the [literature map](../../literature/MAP.md). The [derivation](derivation.md) uses the cubic vertex, the two ordered triangle contractions and the full rational correction space. The deformation is $\rho=12345/678$, $h_e=4321/97$. These are perturbative ranks in the twisted complex.

The source labels are total flavour degree $\Theta$, discrete charge $c$, two derivative counts $n_+,n_-$ and letter number $Y$. Each row gives source dimensions. $R=Q_1\mathcal O_1$ is the obstruction for the indicated representatives with $Q_2\mathcal O_0=0$. The last two columns give the rank of $\operatorname{im}Q_0+Q_1\ker Q_0$ at the target before and after adjoining all such $R$.

| Level | $(\Theta,c;n_+,n_-)_Y$ | $\dim E_1$ | $\operatorname{rank}d_1$ | $\dim E_2$ | $\operatorname{rank}d_2$ | $\dim E_\infty$ | Before | After |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| [14](level14.log) | $(7,0;0,0)_5$ | 5 | 3 | 2 | 1 | 1 | 12 | 13 |
| [16](level16.log) | $(8,0;0,0)_6$ | 4 | 1 | 3 | 1 | 2 | 138 | 139 |
| [17](level17.log) | $(7,0;1,0)_5$ | 5 | 3 | 2 | 1 | 1 | 27 | 28 |

[pages.py](pages.py) constructs a cochain pair and a separating functional in each block. Every pairing is printed as a reduced rational. The logs record deterministic basis and column choices. At level 17 translation of level 14 representatives spans the classical cohomology. This avoids assuming that the direct two-loop operator kills arbitrary cocycles at level 17.

## Published witness

At public [revision 89c6476](https://github.com/lbotao399-stack/quantum-lifts-results/tree/89c6476a8b36e419f9e6c550fc71c69989f712ef/certificates), there is a polynomial certificate for level 14 and run logs for 14 and 17. No separate level 16 certificate occurs in that tree. The three matrix calculations above are independent of the archive.

[certificate.py](certificate.py) reads the four polynomials $\mathcal O_0,\mathcal O_1,\lambda,\mu$ at level 14. The first two have 12,062 and 15,260 terms. [Replay](certificate.log) verifies gauge invariance and the identities

$$
Q_0\mathcal O_0=0,\quad
Q_0\mathcal O_1=-Q_1\mathcal O_0\ne0,\quad
Q_0 R=0,\quad
\lambda Q_0=0,\quad
\lambda Q_1=\mu Q_0,\quad
\lambda R\ne0 .
$$

The two functional identities hold on all 19 and 482 spanning trace products in their respective domains. Thus $\lambda$ kills every possible change of the residual. The final value matches the stored rational. At level 17 differentiation of the published cochains gives 58,556, 46,498 and 2,876 terms in $\partial_{+\dot+}\mathcal O_0$, $\partial_{+\dot+}\mathcal O_1$ and $\partial_{+\dot+}R$. All three counts and the cochain equations pass. The level 17 archive records a pairing value but omits its functional. The independent matrix calculation supplies a new dual witness.

## Replay

Run in this directory with Python 3.11 or later and python-flint (tested with 3.14.3 and 0.9.0). The first three commands need no external data.

```sh
python3 -B pages.py 14 | cmp - level14.log
python3 -B pages.py 16 | cmp - level16.log
python3 -B pages.py 17 | cmp - level17.log
python3 -B certificate.py /path/to/quantum-lifts-results | cmp - certificate.log
```

For the last command use a local Git checkout with the three [pinned blobs](published.py) available. The script reads them without checkout changes and verifies each object ID. No other LS or $\beta$-deformation sector is needed for A36 and B102. The displayed three lifts alone do not establish the totals in A15, A32 or B101, or the complete tables in A34 and A35.
