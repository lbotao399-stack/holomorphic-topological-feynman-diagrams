import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from base import *

D=208
C=[[comb(n,k) for k in range(n+1)] for n in range(D+1)]

def elevate(b):
    d=len(b)-1
    return [iv(sum(b[k]*F(C[d][k]*C[D-d][i-k],C[D][i])
                  for k in range(max(0,i-D+d),min(d,i)+1))) for i in range(D+1)]

def right(b):
    d=len(b)
    return [F(0)]+[v*F(i,d) for i,v in enumerate(b,1)]

def left(b):
    d=len(b)
    return [v*F(d-i,d) for i,v in enumerate(b)]+[F(0)]

def derivative(b):
    return [(len(b)-1)*(v-u) for u,v in zip(b,b[1:])]

def modes(U=F(1)):
    rows=[]
    for j in range(104):
        b=modes_bern(j)
        if U<1:
            d=len(b)-1
            # Direct Bernstein restriction in u=U z, then reverse to ascending X.
            c=[b[k]*C[d][k] for k in range(d+1) if b[k]]
            b=[sum(c[k]*U**(d-k)*F(C[k][i-d+k],C[d][i])*(1-U)**(i-d+k)
                   for k in range(max(0,d-i),len(c))) for i in range(d+1)][::-1]
        assert min(b)>=0 and max(b)>0
        def lift(q):
            l,r=left(q),right(q)
            return [x+y for x,y in zip(l,r)]
        def Xmul(q):
            r=right(q); return [U*x+(1-U)*y for x,y in zip(r,lift(q))]
        B=[U*v for v in left(b)]
        V=[y-2*x+z for y,x,z in zip(B,Xmul(b),Xmul(left(derivative(b))))]
        rows.append([elevate(x) for x in (V,derivative(V),B,derivative(B))])
    return rows

def split(row):
    lefts=[row[0]];rights=[row[-1]]
    while len(row)>1:
        row=[((x[0]+y[0])>>1,(x[1]+y[1]+1)>>1) for x,y in zip(row,row[1:])]
        lefts.append(row[0]);rights.append(row[-1])
    return lefts,rights[::-1]

# Weight and scale denominators are reused unchanged across source cells.
PRODUCT=[(S*comb(2*D,k),[(i,k-i,C[D][i]*C[D][k-i])
                         for i in range(max(0,k-D),min(D,k)+1)])
         for k in range(2*D+1)]

def product_difference(V,Vp,B,Bp):
    out=[]
    for den,row in PRODUCT:
        lo=hi=0
        for i,j,w in row:
            a=[x*y for x in Vp[i] for y in B[j]]
            b=[x*y for x in V[i] for y in Bp[j]]
            lo+=w*(min(a)-max(b));hi+=w*(max(a)-min(b))
        out.append((lo//den,-(-hi//den)))
    return out

def main():
    rows=modes(); right_rows=modes(F(1,32))
    r=F(3136,209*210)*F(214,212)**5
    assert r<F(1,12)
    tail=F(56**208*212**5,f(208))/(1-r)
    assert tail<F(1,10**17)
    t=iv(-tail,tail)
    cnt={'V+':0,'C-':0};visits=0
    def prove(a,b,lo,hi,rows,depth):
        nonlocal visits
        visits+=1
        if visits>24000:raise SystemExit('UNRESOLVED cell cap')
        v,cc=[(min(z[0] for z in row),max(z[1] for z in row)) for row in rows]
        tag='V+' if v[0]>0 else 'C-' if cc[1]<0 else None
        if tag:
            cnt[tag]+=1
            print(tag,a,b,lo,hi,v if tag=='V+' else cc,flush=True)
            return
        if depth>=9:
            raise SystemExit('UNRESOLVED '+str((a,b,lo,hi,v,cc)))
        l,r=zip(*(split(row) for row in rows));m=(lo+hi)/2
        prove(a,b,lo,m,l,depth+1);prove(a,b,m,hi,r,depth+1)
    import sys
    start=int(sys.argv[1]);assert start in (48,50,52,54)
    for i in range(128):
        a,b=start+F(i,64),start+F(i+1,64)
        combined=[[Z]*(D+1) for _ in range(4)]
        for j,mode in enumerate(rows):
            u=iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j))
            combined=[[add(x,mul(u,y)) for x,y in zip(xx,yy)] for xx,yy in zip(combined,mode)]
        vr=[add(z,t) for z in combined[0]]
        assert vr[0][0]>0 and vr[-1][1]<0
        absbound=F(sum(max(abs(z) for ivalue in row for z in ivalue) for row in combined),S)
        cerr=tail*absbound+2*tail*tail
        CI=[add(z,iv(-cerr,cerr)) for z in product_difference(*combined)]
        pair=(vr,CI); lo,hi=F(0),F(1)
        for _ in range(5):
            l,r=zip(*(split(row) for row in pair));m=(lo+hi)/2
            prove(a,b,lo,m,l,0);pair=r; lo=m
        assert lo==F(31,32)
        combined=[[Z]*(D+1) for _ in range(4)]
        for j,mode in enumerate(right_rows):
            u=iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j))
            combined=[[add(x,mul(u,y)) for x,y in zip(xx,yy)] for xx,yy in zip(combined,mode)]
        vr=[add(z,t) for z in combined[0]]
        absbound=F(sum(max(abs(z) for ivalue in row for z in ivalue) for row in combined),S)
        cerr=tail*absbound+2*tail*tail
        CI=[add(z,iv(-cerr,cerr)) for z in product_difference(*combined)]
        prove(a,b,lo,F(1),(vr,CI),0)
    print('PASS native activating-branch curvature',start,start+2,visits,cnt,'scale',S)
if __name__=='__main__':main()
