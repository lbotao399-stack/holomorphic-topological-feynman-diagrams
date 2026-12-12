# Complete fourth-order C⁴ rooted kernels

The sector is the cubic $\mathbb C^{4\vert1}$ supercharge, with internal
interaction cycles removed by the existing odd-diagonal identity.

**All 63 rooted classes are integrated, including all 4,284 original
first-current components.** The complete source formula and every finite
original-current word reduce to the explicit factorial sum in
[PROOF.md, equation (6)](PROOF.md). There are no unevaluated scalar periods.

The proof uses the original sixteen-row cotree-current Jacobian. It checks
the source coefficients and the determinant row operations as polynomial
identities, before any source assignment. The resulting source polynomial
has degree $16+s$ for a word of $s$ currents. Its coefficients are rational,
and the full integral is absolutely convergent for every finite word.

The general simplex-moment method is inherited from the existing
[five-loop twistor calculation](../../circuit-general/five-loop-twistor-sp/README.md).
The new work is the complete eight-dimensional fourth-order evaluation,
the full original-source coefficient archive, and the polynomial
certificate relating every reduction to the original density.

## Exact certificates

| Check | Complete count |
|---|---:|
| Rooted classes | 63 |
| Tight / other reduction plans | 36 / 27 |
| Original source-to-edge coefficient polynomials | 13,923 |
| Nonzero monomials in those polynomials | 185,377 |
| Polynomial conservation identities | 11,466 |
| Polynomial voltage identities | 3,276 |
| Full-source differential-row identities | 52,416 |
| Tight local-matrix coefficient identities | 8,424 |
| Bare rational values in the census | 63 |
| Original first-current components in the census | 4,284 |
| Integrated original-vertex equations | 3,528 |
| Additional nonzero-source bare controls | 2 |
| Additional first-current controls | 136 |
| Mixed second / repeated third-current controls | 2 / 2 |

[charts.json.gz](charts.json.gz) contains all original edge labels, all sixteen
coordinate names, every barycentric block, all original resistance
monomials, the orientation, the original cotree and every source
coefficient. The chart archive is deterministic gzip-compressed UTF-8 JSON; `gzip -dc charts.json.gz` recovers every coefficient. The SHA-256 in the certificate is computed on the uncompressed JSON bytes. [algebra.json](algebra.json) records the complete polynomial
checks and the archive hash. [kernels.json](kernels.json) contains all 63
source assignments and every rational current component, without omitted
zero entries.

The separately expanded original Jacobians in
[direct.json](direct.json) and [controls.json](controls.json) have
882,440, 178,426, 251,552 and 101,490 nonzero monomials in the four nonzero
examples. All bare values and all 272 original first-current components
agree with the factorized integrations. The two higher words on each of
the last two graphs also agree. The zero-density census assignment of
entry 63 is checked separately as an identically zero determinant.

## Representative exact evaluations

At the complete source assignments in kernels.json,

$$
K_{\Gamma_1}=-\frac{25795295861}{34836480000},
\qquad
K_{\Gamma_{13}}=-\frac{1501601084527}{22574039040000}.
$$

The zero census values of entries 41 and 63 result from their particular
source assignments. The alternative sources in controls.json give

$$
K_{\Gamma_{41}}=-\frac{137789636471}{470292480000},
\qquad
K_{\Gamma_{63}}=\frac{2231024609}{2322432000}.
$$

Thus every one of the 63 graph kernels has an explicitly integrated
nonzero rational source witness. Original edges and holomorphic indices
are zero-based in the machine-readable files. At the latter sources,

$$
\begin{aligned}
\int y_{9}^{3}y_{16}^{3}\,\Omega_{\Gamma_{41}}
&=-\frac{690997502424653}{11061279129600000},\\
\int (y_{9}^{3})^3\,\Omega_{\Gamma_{41}}
&=\frac{140940397060787}{2633637888000000},\\
\int y_{7}^{0}y_{8}^{2}\,\Omega_{\Gamma_{63}}
&=-\frac{3027218744065009}{2370274099200000},\\
\int (y_{7}^{0})^3\,\Omega_{\Gamma_{63}}
&=\frac{599371986015058217}{193572384768000000}.
\end{aligned}
$$

The graph entry labels here refer to the archived ordered graphs. They
must not be substituted for another catalogue's numbering without checking
the original edge list.

## Complete bare table

Every row uses its complete thirteen-source assignment in kernels.json.
The zero source assignments in rows 41 and 63 have the additional nonzero
controls above.

| Entry | Rooted automorphism order | Bare kernel |
|---:|---:|---:|
| 1 | 2 | $-25795295861/34836480000$ |
| 2 | 1 | $-48142800105763/25082265600000$ |
| 3 | 1 | $445077173749/522547200000$ |
| 4 | 1 | $-3389948557/34836480000$ |
| 5 | 2 | $20103151177897/75246796800000$ |
| 6 | 1 | $-1297520243/403107840000$ |
| 7 | 2 | $-19142277793727/4514807808000$ |
| 8 | 1 | $1666804530689/3135283200000$ |
| 9 | 1 | $16868155919/752467968000$ |
| 10 | 2 | $13449560351/313528320000$ |
| 11 | 1 | $-204800407632971/45148078080000$ |
| 12 | 1 | $486984852169/139345920000$ |
| 13 | 1 | $-1501601084527/22574039040000$ |
| 14 | 1 | $1616016473927/470292480000$ |
| 15 | 1 | $-501603959952601/2090188800000$ |
| 16 | 1 | $594958259807/268738560000$ |
| 17 | 2 | $4649649199529/1567641600000$ |
| 18 | 1 | $74128594361/313528320000$ |
| 19 | 2 | $-15402459287/20901888000$ |
| 20 | 1 | $-475813013/44089920000$ |
| 21 | 1 | $-123302287/223948800000$ |
| 22 | 1 | $267711173/12597120000$ |
| 23 | 1 | $-244445232797/209018880000$ |
| 24 | 1 | $-59587555493/69672960000$ |
| 25 | 2 | $1226831690729/752467968000$ |
| 26 | 2 | $-853288828501/2508226560000$ |
| 27 | 2 | $-96037834805419/22574039040000$ |
| 28 | 1 | $9328865325173/1074954240000$ |
| 29 | 1 | $1651457/49545216$ |
| 30 | 1 | $-46585396447/11612160000$ |
| 31 | 1 | $-32648435917/3919104000$ |
| 32 | 1 | $4992568247/483840000$ |
| 33 | 2 | $-10268285231/150493593600$ |
| 34 | 2 | $3089248277/209018880000$ |
| 35 | 2 | $-20932848883/4354560000$ |
| 36 | 8 | $95566221314093/313528320000$ |
| 37 | 2 | $-49940918917/3762339840000$ |
| 38 | 2 | $-604153171/43545600000$ |
| 39 | 2 | $-1052001883/19595520000$ |
| 40 | 2 | $2456187333101/69672960000$ |
| 41 | 4 | $0$ |
| 42 | 2 | $10504077779329/1881169920000$ |
| 43 | 1 | $5633593039/6688604160$ |
| 44 | 1 | $139050941573/3009871872000$ |
| 45 | 1 | $3183844777/67184640000$ |
| 46 | 2 | $-205791961/8957952000$ |
| 47 | 1 | $-1805644185049/62705664000$ |
| 48 | 1 | $-1377087877/54177693696$ |
| 49 | 1 | $1045916491/18579456000$ |
| 50 | 2 | $23062401389173/6772211712000$ |
| 51 | 1 | $-21743612439953/1003290624000$ |
| 52 | 2 | $39880809413/13063680000$ |
| 53 | 1 | $-1285300423/75246796800$ |
| 54 | 1 | $-11178258059/3344302080000$ |
| 55 | 2 | $4805020301/313528320000$ |
| 56 | 1 | $-132563491/124416000$ |
| 57 | 2 | $614850545963/211631616000$ |
| 58 | 1 | $24816023/2090188800$ |
| 59 | 2 | $-177080671/279936000$ |
| 60 | 1 | $2825511553/5225472000$ |
| 61 | 2 | $29073911561/35831808000$ |
| 62 | 8 | $-2877305717/253957939200$ |
| 63 | 2 | $0$ |

## Reproduction

From the repository root:

    python explore/taxonomy/8d-order-four/algebra.py
    python explore/taxonomy/8d-order-four/integrate.py --workers 4
    python explore/taxonomy/8d-order-four/direct.py 1 13 63
    python explore/taxonomy/8d-order-four/controls.py

The full census took 704.8 seconds with four workers. The separate
three-graph determinant integration took 107.0 seconds. The additional
nonzero-source and higher-current controls took 800.5 seconds. These
timings describe the recorded runs; they are not required outputs.
The complete generation logs are included.

The finite factorial theorem follows from the original-current polynomial
identities, the unit triangular determinant identity and the elementary
simplex integral; its general-word conclusion is an analytic derivation
with exact coefficient certificates. The listed integrations are direct
exact checks. The all-order sign and rooted weights are inherited from
the earlier sign proof. No new physical-color fourth-order square or
ten-dimensional anomaly-class calculation is claimed here.
