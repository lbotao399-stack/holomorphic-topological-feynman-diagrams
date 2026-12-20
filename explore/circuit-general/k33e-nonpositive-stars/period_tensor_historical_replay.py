import sys,types
def M(n,s):
 m=types.ModuleType(n);sys.modules[n]=m;exec(s,m.__dict__);return m
flint=M('flint',"from sympy.polys.rings import ring\nfrom sympy import QQ\nclass C:\n @staticmethod\n def get(names):\n  obj=C()\n  obj.rr,*obj.gg=ring(names,QQ)\n  return obj\n def gens(self):return self.gg\n def constant(self,k):return self.rr(k)\n def from_dict(self,d):return self.rr.from_dict(d)\nfrom sympy.polys.rings import PolyElement\nPolyElement.total_degree=lambda p:max((sum(m) for m in p),default=0)\nfmpq=QQ\nfmpq_mpoly_ctx=C\nfrom sympy.polys.rings import PolyElement\n_orig_diff=PolyElement.diff\nPolyElement.derivative=lambda p,i:_orig_diff(p,p.ring.gens[i])\n_orig_compose=PolyElement.compose\nPolyElement.compose=lambda p,*a:_orig_compose(p,list(zip(p.ring.gens,a)))\n")
from pathlib import Path
base=Path(sys.argv[1]);
for name in ("star","boundary","combine","plane"):
 globals()[name]=M(name,(base/(name+".py")).read_text())
ordinary=M('ordinary',"T={\n(0,0,2):('z3',[4,0,0,0]),(0,1,1):('z3',[0,-2,-2,0]),(0,2,0):('z3',[0,0,0,4]),(1,0,0):('z3',[0,-6,6,0]),\n(1,0,2):('z5',[0,-20,20,0]),(1,1,1):('z5',[0,-10,10,0]),(1,2,0):('z5',[0,-20,20,0]),(2,0,0):('z5',[-40,-20,-20,-40]),\n(2,0,1):('z3*z3',[-24,-24,-24,0]),(2,1,0):('z3*z3',[0,-24,-24,-24])}\ndef labels(i,j,k,l,n,p,q):\n assert (i,j) in [(-1,0),(0,-1)] and (k,l) in [(-1,0),(0,-1)]\n z,vals=T.get((n,p,q),('',[0]*4))\n v=vals[2*(i==0)+(k==0)]\n return {z:v} if v else {}\n")
G=[(0,1),(0,3),(1,3),(2,3),(0,4),(0,5),(1,4),(1,5),(2,4),(2,5)]
for q,a in [(3,(1,1,2,1,2,2,1,2,2,1)),(3,(1,1,2,1,1,2,2,1,2,2)),(4,(3,1,1,3,2,2,3,3,1,1)),(6,(1,5,1,1,1,3,5,3,5,5))]:
 ps=combine.from_record(dict(core_edges=G,q=q,denominator=1,terms=[[a,'1']]))
 print(q,a,len(ps),flush=True); print(plane.evaluate(plane.reduce_plane(combine.plane(q,ps))),flush=True)
