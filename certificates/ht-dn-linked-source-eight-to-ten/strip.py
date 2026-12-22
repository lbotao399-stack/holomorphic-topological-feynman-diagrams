from base import *

def main():
    rows,masses=modes()
    assert F(124,122)*F(123,121)**4*F(18,123)<F(1,6)
    et=F(6,5)*(2*122*F(121,2)**4*3**121/f(60)+123*F(122,2)**4*3**122/f(61))
    assert et<F(1,10**12)
    hlo=F(9,8)
    assert F(64,62)*F(63,61)**3*F(2,63)*hlo*hlo<F(1,16)
    etlo=F(16,15)*(2*62*F(61,2)**3*hlo**61/f(30)+63*F(62,2)**3*hlo**62/f(31))
    assert etlo<F(1,10**12)
    jt=F(10**74,f(74))/(1-F(100,75*76))
    assert jt<F(2,10**18)
    tails=[iv(-q*jt,q*jt) for q in (1,1,2,8)]
    h_cache={}; l_cache={}
    def cell(a,b,hl,hh):
        assert 8<=a<b<=10 and F(1,262144)<=hl<hh<=3
        if (a,b) not in l_cache:
            l_cache[a,b]=[iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j)) for j in range(37)]
        if (hl,hh) not in h_cache:
            if hh<=hlo:
                hr=iv(hl,hh)
                h_cache[hl,hh]=[[add(horner(p[:61],hr),iv(-etlo,etlo)) for p in row[:4]] for row in rows]
            else:
                assert hl>=1
                m=(hl+hh)/2; w=(hh-hl)/2; h=iv(m)
                inc=iv(-2*w/m,2*w/m)
                block=[]
                for j,row in enumerate(rows):
                    center=[add(horner(p,h),iv(-et,et)) for p in row]
                    # Fifth midpoint entry is exact directed D^3G (D^4 H).
                    block.append([add(add(v,mul(center[k+1],inc)),
                                      iv(-q*w*w*masses[j]/(2*hl*hl),q*w*w*masses[j]/(2*hl*hl)))
                                  for k,(v,q) in enumerate(zip(center,(14,58,326,2314)))])
                h_cache[hl,hh]=block
        out=list(tails)
        for u,r in zip(l_cache[a,b],h_cache[hl,hh]):
            out=[add(x,mul(u,y)) for x,y in zip(out,r)]
        H,G,DG,D2G=out
        return H,sub(mul(H,DG),mul(G,G)),sub(mul(H,D2G),mul(G,DG))
    visits=0; counts={'J+':0,'J-':0,'DJ-':0}
    def prove(a,b,x,y,d):
        nonlocal visits
        visits+=1
        if visits>40000:raise SystemExit('UNRESOLVED 40000-cell cap')
        H,J,DJ=cell(a,b,x,y)
        tag='J+' if J[0]>0 else 'J-' if J[1]<0 else 'DJ-' if DJ[1]<0 else None
        if H[0]>0 and tag:
            counts[tag]+=1
            print(tag,a,b,x,y,H,J,DJ,d,flush=True);return
        if d==12:raise SystemExit('UNRESOLVED '+str((a,b,x,y,H,J,DJ)))
        if b-a>=2*(y-x):
            m=(a+b)/2;prove(a,m,x,y,d+1);prove(m,b,x,y,d+1)
        else:
            m=(x+y)/2;prove(a,b,x,m,d+1);prove(a,b,m,y,d+1)
    for l in range(32):
        a,b=8+F(l,16),8+F(l+1,16)
        for k in range(16):prove(a,b,F(1,262144)+F(262143*k,4194304),F(1,262144)+F(262143*(k+1),4194304),0)
        for k in range(32):prove(a,b,1+F(k,16),1+F(k+1,16),0)
    print('PASS middle',visits,counts,'scale',S)
if __name__=='__main__':main()
