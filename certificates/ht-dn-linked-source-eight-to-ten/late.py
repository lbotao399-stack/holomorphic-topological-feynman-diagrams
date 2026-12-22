from base import *
def shape():
    # V=(1-3X)g+X(1-X)g', g=rho/(1-X)^2.
    D=75
    out=[]
    for j in range(37):
        raw=[(i+1)*v for i,v in enumerate(density(j)[1:])]
        q=[]
        for i,r in enumerate(raw):
            q.append(r+(2*q[-1] if i else 0)-(q[-2] if i>=2 else 0))
        assert q[-2:]==[0,0]
        v=[F(0)]*(len(q)-1)
        for k,r in enumerate(q[:-2]):
            v[k]+=(1+k)*r
            v[k+1]-=(3+k)*r
        def bern(poly):
            return [iv(sum(poly[k]*F(comb(i,k),comb(D,k)) for k in range(min(i+1,len(poly)))))
                    for i in range(D+1)]
        out.append((bern(v),bern([(i+1)*r for i,r in enumerate(v[1:])])))
    return out

def main():
    V=shape(); rows,masses=modes()
    assert F(124,122)*F(123,121)**3*F(18,123)<F(1,6)
    et=F(6,5)*(2*122*F(121,2)**3*3**121/f(60)+123*F(122,2)**3*3**122/f(61))
    assert et<F(1,10**12)
    jt=F(10**74,f(74))/(1-F(100,75*76))
    assert jt<F(2,10**18)
    # For j≥13, sup(|V|,|V'|) <= (2j+4)^5. Weight ratio bounded by its value at j=13.
    r=F(100,75*76)*F(80,78)**5
    assert r<F(1,50)
    vt=F(10**74*78**5,f(74))/(1-r)
    assert vt<F(1,10**9)
    z=iv(-vt,vt)
    h=iv(3)
    dg=[add(horner(row[2],h),iv(-et,et)) for row in rows]
    for l in range(128):
        a,b=8+F(l,64),8+F(l+1,64)
        u=[iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j)) for j in range(37)]
        ans=iv(-2*jt,2*jt)
        for x,y in zip(u,dg):ans=add(ans,mul(x,y))
        print('DG at p9',a,b,ans,'scale',S,flush=True)
        if ans[1]>=0:raise SystemExit('UNRESOLVED DG at p9')
        v=[z]*76;dv=[z]*76
        for w,(vs,dvs) in zip(u,V):
            v=[add(x,mul(w,y)) for x,y in zip(v,vs)]
            dv=[add(x,mul(w,y)) for x,y in zip(dv,dvs)]
        def prove(bs,ds,lo,hi,depth):
            lower=min(x[0] for x in bs);upper=max(x[1] for x in bs)
            du=max(x[1] for x in ds)
            tag='V+' if lower>0 else 'V-' if upper<0 else 'DV-' if du<0 else None
            if tag:
                print(tag,a,b,lo,hi,lower,upper,du,flush=True);return
            if depth==8:raise SystemExit('UNRESOLVED V shape '+str((a,b,lo,hi)))
            def split(row):
                left=[row[0]];right=[row[-1]]
                while len(row)>1:
                    row=[mul(iv(F(1,2)),add(x,y)) for x,y in zip(row,row[1:])]
                    left.append(row[0]);right.append(row[-1])
                return left,right[::-1]
            bl,br=split(bs);dl,dr=split(ds);m=(lo+hi)/2
            prove(bl,dl,lo,m,depth+1);prove(br,dr,m,hi,depth+1)
        assert v[0][0]>0 and v[-1][1]<0
        prove(v,dv,F(0),F(1),0)
    print('PASS all lambda: DG(9)<0 and radial V exactly one downward zero')

if __name__=='__main__':main()
