from fractions import Fraction as F
from math import factorial

def solve(rs,mu,R,m=None):
    r=min(rs); ds=[i-r for i in rs]
    def entry(a,b):
        z=r+a+b
        if m is None:return F(1,z)
        w=m+1
        return F(factorial(z+w-1)*factorial(w),factorial(z+2*w))
    G=[[entry(i,j) for j in ds] for i in ds]
    B=[F(u)/R**q for q,u in zip(rs,mu)]
    A=[row+[value] for row,value in zip(G,B)]
    for k in range(len(A)):
        z=A[k][k]; assert z>0
        A[k]=[v/z for v in A[k]]
        for i in range(len(A)):
            if i!=k:
                q=A[i][k]
                A[i]=[x-q*y for x,y in zip(A[i],A[k])]
    c=[row[-1] for row in A]
    assert [sum(g*x for g,x in zip(row,c))*R**q
            for q,row in zip(rs,G)]==list(map(F,mu))
    sup=sum(map(abs,c))*(F(1) if m is None else F(1,4)**(m+1))
    return c,sup

rs=[4,5,6,7]
mu=[-F(1,4),-F(21,160),-F(1,6),-F(143,1610)]
assert solve(rs,mu,16)[1]<F(1,2)
assert solve(rs,mu,64,m=0)[1]<F(1,2)
# Purely synthetic nonconsecutive fifth moment; no physical value claimed.
assert solve(rs+[10],mu+[F(2,7)],128,m=1)[1]<F(1,2)
print('exact sparse inverse-moment replay and positive retention; synthetic fifth fixture only')
