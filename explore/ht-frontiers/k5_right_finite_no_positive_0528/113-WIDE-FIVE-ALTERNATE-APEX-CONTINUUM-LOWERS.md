# Continuum noise lower bounds for the wide alternate-apex design

The five explicit levels (.001,.040,.134,.455,.999) of [the directed alternate-apex design](112-WIDE-FIVE-ALTERNATE-APEX-RAW-SIGNED-CAPS.md) have local raw maximum-error inverse row upper bounds (55.40,571.86,112.42) in (r,γ,|e|), in the unit reduced-gain representative. The exact two physical nuisance-and-shape tangent paths below yield lower bounds (49.7852,569.3328,111.7353) even with the complete continuum of cap readings and unknown common gain and offset. Consequently the three finite-design bounds are within 11.28%, 0.444%, and 0.613% respectively of these continuum lower bounds. These comparisons concern local first-order raw noise and the same alternate physical apex; they do not assert a globally optimal design, a finite nonlinear noise radius, or cross-apex gain calibration.

Use the exact rational tangent velocities encoded below, and the directed Fourier coefficients of the same physical cap. The two signed cap tangents have full-interval sup bounds 1.0000365969960505 and 1.0000541653853705, shown here as diagnostic decimal reports; the actual certificate is the exact interval polynomial bound. On the angle grid the directed cosine series is evaluated exactly in dyadics. Linear interpolation between adjacent grid points is controlled by the sum of sine coefficients weighted by frequency, which bounds the second derivative of the truncated primitive. The analytically certified Fourier tail is added times the tangent coefficient one-norm. For each shape row, the continuum raw local inverse loss is at least the magnitude of the tangent slope divided by the associated full cap tangent sup: take two nearby opposite perturbations and their indistinguishable max-error midpoint. Nuisance velocities are included in the path.

Append the code below inside the primary runner before its final `calc(True)` call. This postprocess uses the same previously computed signed Fourier coefficients, not a new numerical fit. Independent cold replay passed.

```python

 # Optional stronger duals from independent float constrained rectangle scan.
 def absup(p):return max(abs(F(p.l,D)),abs(F(p.h,D)))
 NN=8192;cstep=I(0)
 for j in range(11):cstep=((1+cstep)/2).root()
 sstep=(1-cstep*cstep).root()
 c,s=I(1),I(0);C=[]
 for j in range(NN):
  C.append(c);c,s=c*cstep-s*sstep,s*cstep+c*sstep
 Hstep=F(44,7*NN)
 def whole_tangent(vs,ofs):
  vs=list(map(F,vs));ofs=F(ofs)
  L=[(k,sum((x*v for x,v in zip(row,vs)),I(0))) for k,row in terms]
  scaled=[(k,b/k) for k,b in L]
  Pmax=F(0)
  for j in range(NN//4+1):
   A0=I(ofs)+sum((b*(1-C[(j*k)%NN]) for k,b in scaled),I(0))
   Pmax=max(Pmax,absup(A0))
  K2=sum(k*absup(b) for k,b in L)
  cert=Pmax+K2*Hstep*Hstep/8+Tail*sum(abs(v) for v in vs)
  print("stronger dual sup",float(cert),"grid",float(Pmax),"C2",float(K2),flush=True)
  assert cert<F('1.003')
  return [abs(v)/cert for v in vs[1:]]
 print("alternate radius lower",float(whole_tangent(('-2176.02818194','49.78712237','267.97226577','-37.24718473'),'1')[0]),flush=True)
 lim=whole_tangent(('-3255.94512139','47.17811348','569.36369944','-111.74140254'),'1')
 print("alternate opening/split lower",float(lim[1]),float(lim[2]),flush=True)

```
