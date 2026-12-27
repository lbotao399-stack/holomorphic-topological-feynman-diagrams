"""Rational rank from certified highest columns and unisolvent test waves."""
from first9 import *
def make():
    text=(Path(__file__).resolve().parents[1]/'normal/five.cpp').read_text()
    text=text.replace('p[i][j] = gen() % P;', 'p[i][j] = int(gen() % 7) - 3;')
    text=text.replace('int a = gen() % P, b = gen() % P;\n      u[i] = {md(-a * p[i][1] - b * p[i][2]), a * p[i][0] % P, b * p[i][0] % P};','''int a=gen()%3, b=(a+1)%3;
      u[i][a]=p[i][b]; u[i][b]=-p[i][a];''')
    text=text.replace('vector<W> perms;', 'vector<W> perms; vector<Wave> samples;')
    text=text.replace('el.add(x);','if(el.add(x)>=0) samples.push_back(w);')
    text=text.replace('d + max(32, d / 16)','6*d+60')
    code=text[:text.index('  int n, h, a, b, goal;')]
    code+='''
  int n,h,a,b,goal;
  while (cin >> n >> h >> a >> b >> goal) {
    vector<Slot> slots(a); int d=0;
    cout<<a<<" "<<goal<<"\\n";
    for(auto &S:slots) {
      S.setup(n,d,h); d+=S.d;
      for(int i=0;i<n;i++) cout<<S.orders[i]<<" ";
      cout<<S.d<<"\\n";
      for(auto &col:S.cols) {
        for(int i:col)cout<<i<<" ";
        cout<<"\\n";
      }
      for(auto &w:S.samples) {
        for(int i=0;i<n;i++) {
          for(int v:w.p[i])cout<<v<<" ";
          for(int v:w.u[i])cout<<v<<" ";
        }
        cout<<"\\n";
      }
    }
    assert(d==goal); cout.flush();
  }
}
'''
    Path('sample.cpp').write_text(code)
    subprocess.run(['c++','-O3','-std=c++20','-DPRIME=1009','sample.cpp','-o','sample'],check=True)
def sampled(exe,h,r,mu):
    rows=f['mdata'](mu,h,r,sum(mu)+1,0)[0].splitlines()
    n,j,a,b,d=map(int,rows[0].split())
    text='\n'.join(rows[:len(rows)-b])+'\n'
    exe.stdin.write(text);exe.stdin.flush()
    assert tuple(map(int,exe.stdout.readline().split()))==(a,d)
    blocks={}
    for _ in range(a):
        *profile,x=map(int,exe.stdout.readline().split())
        columns=[tuple(map(int,exe.stdout.readline().split())) for j in range(x)]
        samples=[]
        for j in range(x):
            z=list(map(int,exe.stdout.readline().split()))
            samples.append(tuple((tuple(z[i:i+3]),tuple(z[i+3:i+6])) for i in range(0,len(z),6)))
        blocks[tuple(profile)]=(columns,samples)
    return blocks
from itertools import combinations,permutations
from functools import cache
import flint
@cache
def sign(t):
    return (-1)**sum(i>j for i,j in combinations(t,2))
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def det(A):
    if len(A)==1:return A[0][0]
    if len(A)==2:return A[0][0]*A[1][1]-A[1][0]*A[0][1]
    a,b,c=A
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
@cache
def mask(k,n):
    return tuple(i for i in range(n) if k>>i&1)
def evaluate(w,M):
    ans={}
    p=tuple(x[0] for x in w)
    r=tuple(x[1] for x in w)
    u=tuple(v[::-1] for v in r)
    n=len(w)
    for k in M:
        if k>=128:
            i,j=divmod(k-128,6)
            ans[k]=dot(r[i],p[j])
        elif k>=64: ans[k]=det([u[i] for i in mask(k-64,n)])
        else: ans[k]=det([p[i] for i in mask(k,n)])
    return ans
def deriv(h,r,src,dst):
    table={};index=0
    for m,(cols,waves) in src.items():
        table[m]=(index,cols,{x for c in cols for x in c})
        index+=len(cols)
    rows=[]
    for p,(cc,waves) in dst.items():
        terms=[]
        for i,j in combinations(range(h+1+r),2):
            if i>h:continue
            order=list(p);order[i]+=order[j]-1
            base=[k for k in range(h+1) if k not in (i,j)]
            if j<=h:base.append(i)
            for v in permutations(base):
                q=v+tuple(i if k==j else k for k in range(h+1,h+1+r))
                m=tuple(order[k] for k in q)
                if m not in table:continue
                sg=(-1)**(i+j)*sign(tuple(-1 if k==i else k for k in q))
                terms.append((i,j,q,m,sg))
        for w in waves:
            row=[0]*index
            for i,j,q,m,sgn in terms:
                off,cols,M=table[m]
                a,b=w[i];c,d=w[j]
                lo=(a,tuple(-dot(a,d)*t for t in b))
                hi=(c,tuple(dot(c,b)*t for t in d))
                if not any(lo[1]) and not any(hi[1]): continue
                X=evaluate(tuple(lo if k==i else w[k] for k in q),M)
                Y=evaluate(tuple(hi if k==i else w[k] for k in q),M)
                for z,C in enumerate(cols):
                    # Homogeneous interpolation with a repeated slot.
                    key=q.index(i)
                    coeff=[1]+[0]*p[j]
                    for letter in C:
                        if letter<128: moving=(letter>>key)&1
                        else: moving=key in divmod(letter-128,6)
                        if not moving:
                            c0=X[letter]
                            if not c0:coeff[-1]=0;break
                            coeff=[c0*t for t in coeff]
                        else:
                            x,y=X[letter],Y[letter]
                            coeff=[x*t+y*u for t,u in zip(coeff,[0]+coeff)]
                    row[off+z]+=sgn*coeff[-1]
            rows.append(row)
    return flint.fmpz_mat(rows)
def check(exe,h,r,mu,expected):
    src=sampled(exe,h,r,mu)
    dst=sampled(exe,h+1,r,mu)
    a=deriv(h,r,src,dst)
    rk=a.rank()
    print('rational outgoing',h,r,mu,a.nrows(),a.ncols(),rk,flush=True)
    assert rk==expected
if __name__=='__main__':
    if not Path('sample').exists():make()
    with subprocess.Popen(['./sample'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as exe:
        for data in ((3,1,(2,2,1),37),(3,1,(3,1,1),63),(4,0,(5,2,0),101)):
            check(exe,*data)
        exe.stdin.close()
