"""Read-only finite collision census; no period/mode evaluations."""
import hashlib, json, sys
import numpy as np
TAG="cubic-S-plus-tA-source-20261221"
path,expected,*zs=sys.argv[1:]
with open(path,"rb") as stream: sha=hashlib.file_digest(stream,"sha256").hexdigest()
assert sha==expected
positions=tuple(map(int,zs)) or tuple(range(15))
assert all(0<=z<=14 for z in positions) and len(set(positions))==len(positions)
with np.load(path,allow_pickle=False) as f:
    assert str(f["source_tag"])==TAG
    st=f["states"];co=f["coef"]
assert st.dtype==np.uint8 and co.dtype==np.int64 and st.shape[1]==10 and len(st)==len(co)
assert np.all(co!=0)
C={z:np.zeros(16,dtype=np.int64) for z in positions}
for lo in range(0,len(st),32768):
    W=st[lo:lo+32768].astype(np.int16)
    k=W[:,5:10]-1
    ga=2*W[:,1:5]-15+k[:,:4]+k[:,1:]
    delta=np.column_stack((np.cumsum(ga[:,::-1],axis=1)[:,::-1],np.zeros(len(k),dtype=np.int16)))
    rail=np.arange(-14,15,dtype=np.int16)[None,:,None]-delta[:,None,:]
    P=np.sum((np.abs(rail)<=k[:,None,:]) & (((rail+k[:,None,:])&1)==0),axis=2,dtype=np.uint8)
    assert np.max(P)<=3
    for z in positions:
        a=P[:,z:];b=P[:,:29-z]
        sel=(a>0)&(b>0)
        C[z]+=np.bincount(4*a[sel]+b[sel],minlength=16)
res={}
for z in positions:
    cnt={f"{p},{r}":int(C[z][4*p+r]) for p in (1,2,3) for r in (1,2,3) if C[z][4*p+r]}
    ell=max((int(p)+int(r)-1 for p,r in [v.split(",") for v in cnt]),default=0)
    angular_zero=int(z==0 or z%2==1)
    pole_order=max(0,ell-angular_zero)
    m=2 if z==0 else 3 if z%2 else 5
    # At x=0 the change y=4*x^2 halves the even pole order.
    yd=(pole_order+1)//2 if z==0 else pole_order
    assert yd<=m
    res[z]={"collision_counts":cnt,"order_bound_in_x":pole_order,"forced_zero_order_at_y":m-yd}
print(json.dumps({"source_tag":TAG,"state_sha256":sha,"states":len(st),"nodes":res},indent=2))
