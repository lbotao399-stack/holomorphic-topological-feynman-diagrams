# Positive ζ(3)ζ(5) in K4⊕₂W4 at q=3

This is an exact mixed-weight graph identity in a different two-separator family, with four actual graph densities and no signed numerator.

Take K4 on vertices (0,1,3,4) in order ((0,1),(0,3),(0,4),(1,3),(1,4),(3,4)). Take W4 with hub 3, ordered rim (4,2,5,6), and edge order ((3,4),(2,3),(3,5),(3,6),(2,4),(2,5),(5,6),(4,6)), i.e. four spokes followed by cyclic rim edges. Glue along common edge 34 and delete this edge from both, ordering the twelve remaining edges as the five K4 edges followed by seven W4 edges. H has seven vertices and six loops.

The two local K4 inputs have dummy edge index 1 and q3 labels R=(2,1,2,1,2,1), M=(1,1,2,2,2,1); period values 1/2 and ζ3/2−1/6. Thus I_R+3 I_M=(3/2)ζ3.
The two W4 inputs have dummy spoke index 2 and labels P=(2,1,2,2,1,2,1,1), Q=(2,2,2,2,1,1,1,1); period values −7ζ3/6+5ζ5/3 and 5ζ3/3−5ζ5/3, respectively. Hence 10 I_P+7 I_Q=5ζ5. All four are strictly convergent; both wheel outputs follow from the exact radial angular residue routine, not PSLQ.

The four H labels are obtained by concatenating the five or seven real edges after deleting the indicated respective dummy. Their sums are 18. In each pair the block excesses are s_K=8−2·3=2 and s_W=10−3·3=1, so the common completed edges have labels 1 and 2 as required. The standard 2-sum scalar factor Γ(3)/(Γ(2)Γ(1)) is 2. Therefore
   10 I_RP + 7 I_RQ + 30 I_MP + 21 I_MQ = 15 ζ3ζ5.
The notation RP is a named H labelling, not an unnormalized product; its actual period equals 2 I_R I_P. In the shared Schwinger chart the four graph monomials are individually strictly positive and appear with positive coefficients. Source and completed graph minimum proper-subgraph margins all equal 1.

Relative support: in this packet the local vectors {R,M} are a basis of the formal span of (1,ζ3), and {P,Q} a basis of the formal span of (ζ3,ζ5). Their formal product basis maps isomorphically onto span (ζ3,ζ5,ζ3²,ζ3ζ5), since the four products of those respective monomial bases are distinct. Hence the coefficients isolating ζ3ζ5 in this packet are unique up to common scale, and all four supports are necessary there. No claim of minimality over other H labels, numerical period independence, or ζ5 irrationality follows.

Replay from the repository with explore/circuit-general/cores on PYTHONPATH. Load verify_weighted.py up to but not including its __main__ block, then append the following. Ran in 0.66s. The 2-sum factor is in papers/I_circuits/sections/periods.tex.
```python

from wheel import integrate
W=((3,4),(2,3),(3,5),(3,6),(2,4),(2,5),(5,6),(4,6))
H=A[:-1]+W[1:]
ra0=(2,1,2,1,2,1)
ra1=(1,1,2,2,2,1)
rb0=(2,1,2,2,1,2,1,1)
rb1=(2,2,2,2,1,1,1,1)
x=s.Symbol('z3');y=s.Symbol('z5')
ans=0
def mm(E,p):
 return min(sum(p[i] for i in I)-3*h for h,I in rows(E))
for ka,ra in zip([1,3],[ra0,ra1]):
 for kb,rb in zip([10,7],[rb0,rb1]):
  aa=ra[:-1]+rb[1:]
  v=integrate(rb[:4],rb[4:],3)
  z=s.expand(2*tetrahedron(A,ra,3)*sum(c*({0:1,3:x,5:y}[k]) for k,c in v.items()))
  print(aa,ka*kb,z,[mm(H,aa),mm(A,ra),mm(W,rb)])
  assert sum(aa)==18 and [mm(H,aa),mm(A,ra),mm(W,rb)]==[1,1,1]
  ans+=ka*kb*z
assert s.expand(ans)==15*x*y
print(s.expand(ans))

```