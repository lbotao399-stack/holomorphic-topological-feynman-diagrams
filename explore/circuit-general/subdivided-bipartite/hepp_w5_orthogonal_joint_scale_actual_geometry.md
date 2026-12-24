# Exact O even-scale / odd-slope geometry

This section is lambda=lambda*+cE+sO, not the original U/V plane and not the full three-variable extension. It uses the cold-verified O midpoint P0, O ear correction P1, and published O cubic. Let a=P0(O), d=P1(O), b=C(O). The complete section is K(c,s)=c^2 s (b s^2+a c^2+d). Independent Machin exact rational intervals give
a in [-0.528088382663227,-0.528088382663226],
d in [0.004195967970092,0.004195967970093],
b in [0.404951071601217,0.404951071601218].
The companion `hepp_w5_orthogonal_joint_scale_actual_geometry.py` validates the exact constituent receipt and generates outward interval boxes.

Because a<0,d>0,b>0, the algebraic zero set is both axes plus the two hyperbola branches opening along c, given by s^2=(-a*c^2-d)/b. They intersect the s=0 axis at c=±c*, with c* in [0.089137977386801,0.089137977386802]. Their asymptotes have absolute slope in [1.141962993913012,1.141962993913013]. At c=1 (original orthogonal source line), the magnitude of either nonzero zero is in [1.137417167500096,1.137417167500097].

The entire line c=0 is critical. Off it and with s=0, the only critical points are the two conic crossings, both saddles at level zero: the Hessian there has both diagonal entries zero and mixed entry -2cd, giving determinant -4d^3/(-a) in [-0.000000559564135,-0.000000559564134]. If c,s are both nonzero, the gradient conditions imply c^2=2b*s^2/a, impossible because a<0. So there are exactly two isolated critical points away from c=0, not four. The normal Hessian on c=0 is 2s(d+b*s^2), positive for s>0, negative for s<0, and zero only at the origin. Thus that line is Morse–Bott transversely away from its degenerate origin.

For 0<|c|<=c*, the sign is the sign of s. For |c|>c*, with s*(c)=sqrt((-a*c^2-d)/b), sign equals sign of s outside |s|>s*(c) and is opposite inside 0<|s|<s*(c). In each open quadrant the hyperbola is one arc from the c-axis to infinity and separates two connected sign regions; across all quadrants there are four positive and four negative connected components. No claim about critical-locus topology of the full three-variable extension is inferred from this section.

All intervals and conclusions are analytic reads of pinned exact coefficients; no physical mode was generated for this audit.
