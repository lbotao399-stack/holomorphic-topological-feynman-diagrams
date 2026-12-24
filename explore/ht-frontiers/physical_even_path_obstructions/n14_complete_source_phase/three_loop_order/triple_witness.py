from compact import Model,F,sys
p=[Model(i,f) for i,f in enumerate(sys.argv[1:],1)]
for j,k in [(0,1),(0,2),(1,2)]:
 l,u=F(1,5),F(2,5)
 for _ in range(12):
  m=(l+u)/2;a,b=p[j].tube(m,m),p[k].tube(m,m)
  if a[0]>b[1]:l=m
  else:u=m
 h=l;l,u=F(1,5),F(2,5)
 for _ in range(12):
  m=(l+u)/2;a,b=p[j].tube(m,m),p[k].tube(m,m)
  if b[0]>a[1]:u=m
  else:l=m
 assert p[j].tube(h,h)[0]>p[k].tube(h,h)[1] and p[k].tube(u,u)[0]>p[j].tube(u,u)[1]
 print(j+1,k+1,h,u,float(h),float(u))
