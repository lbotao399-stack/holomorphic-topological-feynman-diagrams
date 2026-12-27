"""Two unfrozen adjoints for h=3, and two frozen waves."""
from frame9 import *
# All labelled positions stay ordered in every merge.
@cache
def two(h,w):
    s=sum(w)
    if h<0 or s<h-2 or w[0]>s+h+2:return []
    out=[]
    for i in range(-1,s-h+2):
        for j in range(-1,s-h-i+1):
            for y in fields(i):
                if i+1-y[0][0]>s+h+2-w[0]: continue
                for z in fields(j):
                    v=minus(minus(w,y[0]),z[0])
                    if v[0]>sum(v)+h:continue
                    out.extend(x+(y,z) for x in plain(h,v))
    return out

def bd(t):
    out=Counter()
    h=len(t)-2
    for i,j in combinations(range(len(t)),2):
        if i>=h:continue
        for z,a in bracket(t[i],t[j]):
            if j>=h:
                b=t[:i]+t[i+1:j]+(z,)+t[j+1:]
                c=(-1)**(i+1)
            else:
                b,c=insert(t[:i]+t[i+1:j]+t[j+1:h],z)
                if not c:continue
                b=b+t[h:];c*=(-1)**(i+j)
            out[b]+=a*c
    return {x:a%P for x,a in out.items() if a%P}

@lru_cache(40000)
def move_two(t,i,j,N):
    u,v,X=t
    out=Counter()
    if u==j and N!=1:out[(i,v,X)]+=1
    if v==j and N!=2:out[(u,i,X)]+=1
    for l,x in enumerate(X):
        for z,a in move_one(x,i,j):
            if l>=len(X)-2:
                S=X[:l]+(z,)+X[l+1:]
                c=1
            else:
                S,c=insert(X[:l]+X[l+1:-2],z)
                if not c:continue
                S=S+X[-2:]
                c*=(-1)**l
            out[u,v,S]+=a*c
    return {t:a%P for t,a in out.items() if a%P}

exec(compile(code[code.index('def extra('):code.index('def pair(')].replace('X[:-1] if marked else X','X[:-2]'),str(src),'exec'),d)
d.update(basis=two,boundary=bd,move=move_two)
d['H'][(3,2)]=[(9,-2,-3)]*2
d['marked']=2
if __name__=='__main__':
    first(3,4,(12,13,14),10)
