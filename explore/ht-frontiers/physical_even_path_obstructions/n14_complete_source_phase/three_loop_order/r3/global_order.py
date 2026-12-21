from compact import A,B,F,sg
def t(m,g):return m.tube(g,g)
def upper(m,g):
 a,b=F(0),F(50);y=1/g
 assert sg(m.point(b,y))==-1
 for _ in range(20):
  h=(a+b)/2
  if sg(m.point(h,y))==-1:b=h
  else:a=h
 return b
early=[F(14,100)+F(i,1000) for i in range(61)]
late=[F(2,5)+F(i,200) for i in range(121)]
for name,ls,sign in [('early',early,-1),('late',late,1)]:
 for a,b in zip(ls,ls[1:]):
  D=(t(A,a)[0]-upper(B,b)) if sign<0 else (t(B,a)[0]-t(A,b)[1])
  assert D>0,(name,a,b,D)
 else:print(name,'all success')
# Uniform upper bound for the ten-loop high branch.
# Strict signs enclosing the limiting high root.
assert sg(A.point(F(19),F(0)))==-1
assert sg(A.point(F(1),F(0)))==1
assert t(B,F(1))[0]>19
assert F(14,100)<1/F(7027,1000)
print('late tail cutoff comparison',float(t(B,F(1))[0]))
