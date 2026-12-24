# Actual nonzero Gaussian pin modes: strict one-peak elasticity and simple caps

Consider the first three nonzero even Poisson modes j=1,2,3 (orders 2,4,6 in the native expansion). Write the exact mode as H_j(p)=delta_j+A_j(p), A_j=integral A(pX) rho_j(X)dX and G_j=p A_j'. The full elasticity Xi_j=G_j/H_j cannot be decreasing because its exact positive deficit forces limit 0 at p↓0 and positive interior values. In fact each of these three actual modes has precisely one strict ordinary maximum (strict derivative sign on both sides). Its deficit-free elasticity G_j/A_j is strictly decreasing. The scalar deficit A and its elasticity are defined and derived in [SCALAR_PIN.md](SCALAR_PIN.md). They are distinct from the physical boundary response. The following uniform upper caps hold:
`Xi_1<17/60,  Xi_2<181/910,  Xi_3<439/2856.`
These are stronger than 1/2 in the compact positive-measure test without a quadrature table, but do not themselves certify the combined signed score.

## Exact native shape and log curvature guards

The actual densities from the covariance recurrence factor as (1−X)^(j+2) g_j(X)/d_j, with respective power coefficient lists
* j=1: g=(26,53,−39), d=50;
* j=2: g=(166,531,−657,170), d=700;
* j=3: g=(466,2069,−3387,1601,−245), d=3360.
The exact BigInt replay recomputes these from the native covariance rather than fitting sampled data, and verifies every Bernstein coefficient of g strictly positive. It similarly checks the identity
`rho rho' + X rho rho'' − X(rho')² = −(1−X)^(2j+2) h_j(X)/D_j`
and all Bernstein coefficients of h_j strictly positive. Therefore each u↦log rho_j(exp(u)) has strictly negative second derivative on u<0, as does the associated log-coordinate density. It follows that rho_j itself strictly decreases, since its logarithmic slope tends to 0 as u→−infinity. The exact active/mixed masses and deficits are respectively (3/10,17/100,13/100), (13/80,181/2800,137/1400), (17/160,439/13440,989/13440). The caps follow from G_j/A_j<1/2 and A_j/(delta_j+A_j)<mixed_mass/active_mass. The replay is one short rational run, no quadrature.

## Monotonicity of pin-only elasticity and strict full-mode maximum

The same scaled likelihood ratio as for the zero mode proves G_j/A_j strictly decreases, using the log-curvature identity above and the strict scalar elasticity monotonicity. To analyze the full mode, put u=log p and h(u)=d_u log G_j(exp(u)). First h'(u)<0. An elementary proof avoids any possible hidden preservation assumption: for the scalar G use the log pin T density q(s) proportional to exp(3s/2)/(1+exp(s))², strictly log-concave. After x=u+s, the logarithmic derivative of the scalar G is the conditional average of 1−exp(x) under positive weights exp(x−exp(x)) q(x−u). Its derivative is the covariance of this strictly decreasing function with −(log q)'(x−u), strictly increasing, hence strictly negative. Then for the modal G_j, after x=u+log X, repeat the same argument with the already strictly decreasing scalar log derivative and the density exp(x−u)rho_j(exp(x−u)). The moving upper support x=u has zero edge density of order j+2, so the differentiated covariance has no boundary term. Strict opposing monotonicities again give h'<0. The exponential tails and the proven density factors justify differentiation locally in u.

Now Xi'_j=Xi_j(h−Xi_j). At small p, G_j is a positive constant times sqrt(p) and Xi_j tends to 0, so h→1/2 (also by concavity and secant bounds). At large p, G_j~rho_j(0)/p, giving h→−1 by the same secant argument. For detail, G_j=p^(-1) integral_0^p G(y)rho_j(y/p)dy, integral G=1 by Tonelli, and rho_j bounded decreasing; dominated convergence applies. Thus h−Xi_j starts positive and ends negative. Multiplying its derivative equation by exp(integral Xi_j du) gives a strictly decreasing function, since (h−Xi_j)' + Xi_j(h−Xi_j)=h'<0. Exactly one zero follows; there Xi_j''=Xi_j h'<0, so the maximum is ordinary.

As optional no-quadrature endpoint caps, Xi_j<=c sqrt(p) integral sqrt(X)rho_j(X)dX /delta_j early (c=2/sqrt(pi)), and Xi_j<=rho_j(0)/(p c_A,j−rho_j(0)) late whenever the denominator is positive. The latter follows from 1−A(pX) and G(pX) each having integral mass at most rho_j(0)/p as above. Its leading coefficient is rho_j(0)/c_A,j, namely 26/15, 664/455 and 466/357 for these three modes. Nothing here extends the polynomial log-curvature certification to all higher modes or proves combined shape-score monotonicity.

Exact portable replay: `node three_mode_elasticity_replay.js`. It verifies the actual covariance densities, curvature factors, mass deficits and uniform caps without quadrature.
