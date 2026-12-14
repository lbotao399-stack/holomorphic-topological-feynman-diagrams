# Grounded-network check of the ninth length

[Replay](2026-12-13-cartan-ninth.py) · [Receipt](2026-12-13-cartan-ninth.json) · [Derivation](../../explore/five-d-cs-costello/order-six/cartan/ninth.md)

I used the [grounded voltage solution](2026-12-13-cartan-fiber.py) with
three rational response settings on each of the eight cores. One is
the published length setting, two assign new lengths on all nine
edges. The 24 full solves give the responses. The 1,314 reduced
network solves use these responses and do not require choices of
cycles or paths. At each full setting the reconstructed three
star lengths and the original nine-edge determinant agree.

At fixed $r,t$ fit $\alpha,\delta_m$ from the four values of
$(y,z)$ in $\{1,2\}^2$ and check the fit at $(5,3)$. The
$y,z$ coefficients of $\alpha$ agree and the mixed coefficient
of $\delta_m$ is their negative. With the notation of the
derivation form $c=a+d+e$ and $c^2-4(de+gb)$. The latter has
degree at most two separately in $r,t$. Translate the current
setting to $(0,0)$ and interpolate both polynomials on
$\{0,1,2\}^2$.

To recover the signed square, take its positive root at the
origin. Divide each first derivative by twice this root. Subtract
twice the product of these derivatives of the root from the mixed
derivative of the square and divide again by twice the root.
This determines a candidate bilinear expression with its constant
and linear terms included. Squaring it agrees on the entire grid
and hence identically for each setting. An additional network
evaluation at $(7,11)$ also agrees. On the five split cases the
shape is a signed unit and its derivative vanishes. In the other
three cases this derivative is nonzero. Perturb $r$ by $1/101$
and $-1/127$, recover $t$ by solving the bilinear equation at
fixed shape, and recompute the discriminant independently. All
eighteen perturbed shapes agree, including the sign.

For transport, after clearing the two square roots and
$2(v-p)^2$, the proposed formula becomes
$$
  (P'(p)+P'(v))(v-p)+2(P(p)-P(v))
       =2(v-p)^2(v^2-p^2).
$$
The degrees in $v,p,k$ are at most $4,4,1$. The 50 evaluations
form a full interpolation grid, verifying this identity. A fixed
meromorphic form contributes endpoint differentials under
variation in $r$. The simple moving pole adds only integrals
of the fixed forms from the displayed identity. Common cutoff
coordinates must be retained at coincident endpoints so that the
motion of the endpoints is included. This verifies the bound
of three integrations along the response fiber.

Finally the positive control has $\alpha$ factor
$2\epsilon\sqrt{\alpha_*}$ and $\beta$ factor
$(1-1/(1+\epsilon))/(148r)$. The response and shape Jacobians
leave the coefficient $1369\cdot5469/(81200\cdot22\cdot20)$
multiplying $1/(1573r-2455)$. Integration over $r$ reproduces
both the rational multiplier and the logarithm argument in the
receipt.

~~~sh
python3 -B 2026-12-13-cartan-ninth.py | cmp - 2026-12-13-cartan-ninth.json
~~~
