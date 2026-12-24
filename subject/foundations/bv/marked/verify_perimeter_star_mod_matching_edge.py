import sympy as s
u,v,bz,bw,r,t,w=s.symbols("u v bz bw r t w",real=True)
U=[u,v,0]; Z=[bz,bw,0]; RR={(0,1):w,(0,2):r,(1,2):t}; L=r+t+w
G=[[0,0] for i in range(3)]; H={}
for (i,j),d in RR.items():
    x=U[i]-U[j]; z=Z[i]-Z[j]
    g=[x/d,-2*z/d]
    for k in range(2): G[i][k]+=g[k];G[j][k]-=g[k]
    mat=s.Matrix([[d*d-x*x,2*x*z],[2*x*z,-4*z*z]])/d**3
    H[i,j]=H[j,i]=-mat
def d3(i,a,j,b,k,c):
    return 2*G[i][a]*G[j][b]*G[k][c]/L**3-(H[i,j][a,b]*G[k][c]+H[i,k][a,c]*G[j][b]+H[j,k][b,c]*G[i][a])/L**2
rows=[]
for i in range(2):
    j,k=[v for v in range(3) if v!=i]
    for a in range(2):rows.append(s.factor((-1)**(i+1)*(d3(i,a,j,0,k,1)-d3(i,a,j,1,k,0))))
e=s.Matrix(rows)
J=bw*u-bz*v
Fab=s.Matrix([u-v,-2*(bz-bw),v-u,2*(bz-bw)])
Fa=s.Matrix([u,-2*bz,0,0])
Fb=s.Matrix([0,0,v,-2*bw])
X=s.Matrix([-bw,0,bz,0])
f=2*J*(L+w)/(r*t*w**3*L**2)*Fab+2*J/(r*t*w*L**2)*((L+r)/r**2*Fa+(L+t)/t**2*Fb)+2/(r*t*w*L)*X
assert all(s.factor(z)==0 for z in e-f)
assert s.factor(e.dot(s.Matrix([2*bz,u,2*bw,v])))==0
print("all four exact perimeter-star coefficients match modular-edge normal form")
print("weighted Euler annihilator verified for the reduced star")
