"""Injectivity test for cup by the highest quadratic normal field coordinate."""
from first9 import *
def compile_cup(prime):
    src=(Path(__file__).resolve().parents[1]/'normal'/'five.cpp').read_text()
    src=src.replace('while (cin >> n >> h >> a >> b >> goal) {','''while (cin >> n >> h >> a >> b >> goal) {
    int first; cin >> first;
    int blocks; cin >> blocks;''')
    src=src.replace('by[S.orders] = &S;', '''by[S.orders] = &S;''')
    # Source and target profiles differ in total order by one.
    src=src.replace('int lost = 0;', '''struct Cup { int i; Slot *A; };
      vector<Cup> cups;
      if(z>=blocks) {
        for (int i=0;i<=h;++i) if (m[i]==2) {
          W ord{};
          for(int j=0;j<n;++j) ord[j]=m[j+(j>=i)];
          if(by.count(ord)) {
            Slot *S=by[ord]; assert(S->off<first);
            cups.push_back({i,S});
          }
        }
      }
      int lost = 0;''')
    src=src.replace('for (auto &v : r)\n          v = md(v);','''for(auto &cup:cups) {
          int i=cup.i;
          auto &S=*cup.A;
          int factor=w.p[i][0]*w.p[i][0]%P*w.u[i][2]%P;
          for(auto &q:S.perms) {
            Frame p{},u{}; Func ff;
            for(int j=0;j<n;++j) {
              int k=q[j]+int(q[j]>=i);
              p[j]=w.p[k]; u[j]=w.u[k];
            }
            ff.fill(ff.a,p,u,n);
            int s=sign(q,n)*(i%2?-1:1);
            for(int j=0;j<S.d;++j)
              r[S.off+j]+=s*(factor*ff.evaluate(S.cols[j])%P);
          }
        }
        for (auto &v : r)
          v = md(v);''')
    Path('cup.cpp').write_text(src)
    subprocess.run(['c++','-O3','-std=c++20',f'-DPRIME={prime}','cup.cpp','-o',f'cup{prime}'],check=True)
def data(a,h,r):
    text,dim=f['mdata'](a,h,r,sum(a)+1,0)
    lines=text.splitlines()
    n,j,N,M,d=map(int,lines[0].split())
    assert j==h and d==dim
    return n,j,N,M,d,lines[1:len(lines)-M],lines[len(lines)-M:]
def combined(p,h,r,mu,nu):
    n,j,u,v,d,A,B=data(mu,h,r)
    n1,j1,U,V,D,C,E=data(nu,h,r)
    assert n1==n and j==j1
    p.stdin.write(' '.join(map(str,(n,j,u+U,v+V,d+D,d,v)))+'\n')
    p.stdin.write('\n'.join(A+C+B+E)+'\n')
    p.stdin.flush()
    nn,dd,k=map(int,p.stdout.readline().split())
    assert nn==n and dd==d+D
    return dd,k
def one(pool,h,r,mu):
    p,q=pool
    nu=(mu[0]+2,mu[1],mu[2]-1)
    d,x,y,h0=f['check'](p,mu,h,r,sum(mu)+1)
    D,X,Y,H0=f['check'](p,nu,h,r,sum(nu)+1)
    dd,j=combined(q,h,r,mu,nu)
    rem=dd-j-x-X
    print('cup',h,r,*mu,'dim',d,x,y,h0,'to',D,X,Y,H0,'joint',dd,j,rem,flush=True)
    return rem
