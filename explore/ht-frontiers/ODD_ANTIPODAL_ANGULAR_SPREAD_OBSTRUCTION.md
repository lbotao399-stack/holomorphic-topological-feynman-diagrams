# Exact angular-spread obstruction and a balanced N15 connecting path

Use odd-terminal antipodal boundary-origin trees with one direct and one subdivided exposed pin (d=1). For the inactive slopes m_i=tan φ_i in coordinates where all inactive points lie on the open right semicircle, let u_i=√(1+m_i²), α_i their attachment shapes and A=Σ α_i. Write S_g=Σ α_i g_i, and S_{j,+},S_{j,−} for the weighted jth powers of magnitudes of respectively positive/negative slopes. Use the [exact radial coefficients](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md), normalized by K_n=κ_n/E[v^(n/2)].

## Exact spread and asymmetry obstruction

The condition K₁=0 is S_m=0. On this balanced locus, the exact cubic Dirichlet reduction gives
(A)_3 K₃=(A+2)S_u+(S_{m²}−2S_{um}) S_u+2 S_{u m²}−3 S_{m³}.
To see it, write K₃=E[−VU²+V²U−V³/2]+E[U−3V/2]/(A+1); the radial moment ratio is 1/(A+1). Dirichlet degree-three moments with S_m=0 satisfy (A)_3 E[VU²]=2 S_{um} S_u+2S_{u²m}, (A)_3 E[V²U]=S_{m²}S_u+2S_{um²}, and (A)_3 E[V³]=2S_{m³}; finally S_{u²m}=S_{m³} since u²=1+m².

Balance also gives S_{um}=S_{(u−1)m}≤S_{2,+}, since u−1≤|m| and negative slopes contribute nonpositively. And 2S_{um²}−3S_{m³}≥−S_{3,+}+5S_{3,−} since u≥|m|, applied on each sign separately. Thus
(A)_3 K₃≥ S_u[A+2+S_{2,−}−S_{2,+}]+5S_{3,−}−S_{3,+}.
In particular K₃ strictly positive if S_{2,+}≤S_{2,−} and S_{3,+}≤5S_{3,−}; a balanced symmetric slope distribution cannot achieve the second tuning. A stronger consequence uniform in A follows for max |m_i|≤M. The total weighted positive first absolute moment is at most AM/2 by balance, hence S_{2,+}≤AM²/2, S_{3,+}≤AM³/2 and S_u≥A. The lower bound is then at least
S_u[A+2−AM²/2−M³/2].
At M=√2 the bracket is 2−√2>0. Accordingly every d=1, odd-terminal double tuning K₁=K₃=0 requires some inactive |tan φ|>√2. This excludes a whole finite angular region and a broad class of insufficiently positive-skewed configurations, without claiming anything about K₅ on all remaining tunes.

## A balanced connecting family, not a global root claim

For N15 take group shapes (1/2,1,11/2) with slopes x(13−2t), x(t−1), and −x, t∈[0,14/3]. The first group is one subdivided path, the second two subdivided paths, and the last group contains one direct and eight subdivided pins. The weighted slope sum vanishes exactly throughout. At t=0 the latter two group slopes coincide, reproducing the former (1/2,13/2) negative-splitting endpoint; at t=14/3 the first two slopes coincide, reproducing the former (3/2,11/2) positive-splitting endpoint. The [two-group calculations and opposite local directions](FIFTEEN_TERMINAL_ANTIPODAL_BALANCED_SPLIT_DIRECTIONS.md) are exact, but no global sign, number of K₃ roots, or continuity of a chosen K₃ root along this three-group path is proved here.
