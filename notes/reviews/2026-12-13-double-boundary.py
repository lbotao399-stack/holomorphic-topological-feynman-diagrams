"""Independent alternating-minor replay, hard legs in the product-rule order."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import prod
import json

E = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
T = tuple(x[2:] for x in E[2:])
G = tuple(combinations(range(5), 2))
P = tuple(permutations(range(3)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def add(*v):
    return tuple(map(sum,zip(*v)))


def mul(k,v):
    return tuple(k*x for x in v)


def sign(a):
    return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def det(a,b,c):
    return dot(a,cross(b,c))


def planar(x):
    return tuple(x)+(0,)*3


def trans(x):
    return (0,0)+tuple(x)


def rot(x):
    return (x[1],-x[0],0,0,0)


def area(x,y):
    return x[0]*y[1]-x[1]*y[0]


@cache
def move(h,p,v,odd):
    # Return the vector or potential from a single basis wedge e_i e_j.
    i,j = G[h]
    if odd:
        return add(mul(v[j],E[i]), mul(-v[i],E[j]))
    r,s,t = sorted(set(range(5))-{i,j})
    a,b,c = cross((p[r],p[s],p[t]),(v[r],v[s],v[t]))
    return mul(sign((i,j,r,s,t)),add(mul(a,E[r]),mul(b,E[s]),mul(c,E[t])))


def arbitrary(f,g,p,v,odd=False):
    return add(*(mul(f[i]*g[j]-f[j]*g[i],move(h,p,v,odd)) for h,(i,j) in enumerate(G)))


def check_clifford():
    p = (3,1,5,-1,4)
    count = 0
    for odd,h,k,v in product(range(2),range(10),range(10),E):
        if odd:
            v = add(v,mul(-dot(v,p),E[1]))
        a = add(move(h,p,move(k,p,v,odd),1-odd),move(k,p,move(h,p,v,odd),1-odd))
        b = G[h]+G[k]
        target = sum(p[i]*sign((i,)+b) for i in range(5) if len(set((i,)+b))==5)
        z = add(a,mul(-target,v))
        if odd:
            assert not any(z)
        else:
            assert z == mul(z[1],p)
        count += 1
    return count


@cache
def hard(plane,alpha):
    # Representative soft order is 4,1,2,3 on the increasing indices.
    # Reordering the last three gives exactly their determinant sign.
    out = Counter()
    for small in combinations(range(1,7),3):
        soft = dict(zip((0,)+small,(3,0,1,2)))
        for slots in product(range(4,7),repeat=6):
            if any(slots.count(x)%2 for x in range(4,7)):
                continue
            curr = list(alpha)
            parity = [0]*7
            coef = 1
            ordered = iter(slots)
            for h in range(10):
                i = soft[h] if h in soft else next(ordered)
                coef *= (-1)**sum(parity[:i])
                if i>=4:
                    v = move(h,plane[i-4],curr[i-4],parity[i])
                    if not any(v):
                        break
                    curr[i-4] = v
                parity[i] ^= 1
            else:
                for r in product(range(3),repeat=3):
                    out[small,r] += coef*prod(v[j+2] for v,j in zip(curr,r))
    return [(idx,r,n) for (idx,r),n in out.items() if n]


def traces(waves):
    # Polarize by finite differences on the six-dimensional Boolean cube.
    u=v=0
    for flags in product(range(2),repeat=6):
        terms = [(cross(q,c),q) for ok,(q,c) in zip(flags,waves) if ok]
        a = [[sum(x[i]*q[j] for x,q in terms) for j in range(3)] for i in range(3)]
        u += (-1)**sum(flags)*sum(a[i][j]*a[j][i] for i,j in product(range(3),repeat=2))**3
        v += (-1)**sum(flags)*(3*det(*a))**2
    return u,v


def replay(plane,alpha,waves):
    u,v = traces(waves)
    w = det(*alpha)
    scale = area(*plane[:2])**7*w
    assert not (3*u)%2
    counts,values = [],[]
    for ix in P:
        p = tuple(planar(plane[i]) for i in ix)
        h = hard(p,tuple(trans(alpha[i]) for i in ix))
        counts.append(len(h))
        x=y=0
        for order in permutations(waves):
            (q1,q2,q3,q4,q5,q6),(_,_,_,_,c5,c6) = zip(*order)
            # The planar wedge assigned to position 4 has no choice.
            single = det(q6,q4,order[3][1])
            if not single:
                continue
            columns = [tuple(dot(t,move(j,trans(q),trans(c),False))
                             for t,(q,c) in zip(p,order)) for j in range(7)]
            a1 = det(q6,c6,q5)
            a2 = det(q2,q5,c5)*det(q3,q6,c6)
            for small,r,n in h:
                weight = n*single*det(*(columns[j] for j in small))
                if weight:
                    a,b,c = (T[i] for i in r)
                    x += weight*det(a,q1,q2)*det(b,q3,q4)*det(c,q5,c5)*a1
                    y += weight*det(a,b,q1)*det(c,q4,q5)*a2
        values.append((area(*p[:2])**4*x,area(*p[:2])**4*y))
    pair = add(*values)
    assert pair == mul(scale,(3*u-2*v,3*u//2-4*v))
    assert 4*pair[0]-2*pair[1] == 9*scale*u
    assert pair[0]-2*pair[1] == 6*scale*v
    return dict(plane=plane,alpha=alpha,waves=waves,trace_pair=[u,v],scale=scale,
                hard_entries=counts,permutations=values,total=pair)


def shifted(plane,alpha,waves):
    g = -5
    a0 = (-2,3,-1)
    auxiliary = ((2,-1,3),(1,0,-2),(2,3,1))
    shift = auxiliary+(mul(-1,add(*auxiliary,*(q for q,c in waves))),)
    p = tuple(a+b for a,b in zip(plane,shift))
    assert not any(add(*p,*(trans(q) for q,c in waves)))
    w = det(*alpha)
    t = [area(p[i],p[j]) for i,j in ((1,2),(2,0),(0,1))]+[0]
    diff = [x-y for x,y in combinations(t,2)]
    R = prod(diff)*sum(d*d for d in diff)
    assert R
    H=L=0
    fused_tests = []
    mixed_tests = 0
    for j,k,l in ((1,2,3),(2,3,1),(3,1,2)):
        z,x,y = alpha[j-1],alpha[k-1],alpha[l-1]
        u = mul(g,arbitrary(p[k],trans(x),p[l],trans(y)))
        assert dot(add(p[k],p[l]),u)==0
        assert dot(u[2:],z)==-g*area(p[k],p[l])*w
        e = next(v for v in T if det(a0,z,v))
        f,h = trans(z),trans(e)
        d = det(a0,z,e)
        assert arbitrary(f,h,p[0],trans(a0))==mul(d,rot(p[0]))
        assert arbitrary(f,h,p[j],trans(z))==(0,)*5
        v = arbitrary(f,h,add(p[k],p[l]),u,True)
        a = det(v[2:],a0,z)
        assert a==-d*dot(u[2:],z)
        q = area(p[0],p[j])
        assert a%(d*g)==0
        H += q**7*(a//(d*g))
        L -= dot(p[j],rot(p[0]))*area(p[k],p[l])**7*w
        fused_tests.append(dict(pair=(k,l),vector=u,ward_id=[a,d*g,w]))
        # A mixed fusion lies in the same rotated planar line.
        for t1,t2 in waves:
            a = arbitrary(p[j],trans(z),trans(t1),trans(t2))
            assert a==mul(det(z,t1,t2),rot(p[j]))
            f,h = trans(x),trans(y)
            assert arbitrary(f,h,p[j],trans(z))==mul(w,rot(p[j]))
            assert not any(arbitrary(f,h,p[0],rot(p[0]),True))
            assert not any(arbitrary(f,h,p[k],trans(x)))
            assert not any(arbitrary(f,h,p[l],trans(y)))
            assert not any(arbitrary(f,h,trans(t1),trans(t2)))
            mixed_tests+=1
    assert L+H==7*w*R
    # Use unnormalized duals, attaching g^k to each k-th result.
    values = {():w}
    for k in range(1,4):
        z,x,y = alpha[k-1],alpha[k%3],alpha[(k+1)%3]
        b = cross(x,y)
        f,h = trans(x),trans(y)
        for j in range(1,4):
            out = arbitrary(f,h,p[j],trans(alpha[j-1]))
            assert out == mul(w*(j==k),rot(p[j]))
        for j in range(k):
            assert not any(arbitrary(f,h,p[j],rot(p[j]),True))
        for S in combinations(range(6),k):
            d = (-1)**(k*(k+1)//2)*det(*(tuple(waves[i][0] for i in S)+alpha[k:]))
            check = (-1)**k*w*d
            for i,slot in enumerate(S):
                q,c = waves[slot]
                new = arbitrary(f,h,trans(q),trans(cross(q,c)),True)
                assert cross(q,new[2:]) == mul(dot(b,q),cross(q,c))
                check += (-1)**(k+i)*dot(b,q)*values[S[:i]+S[i+1:]]
            assert not check
            values[S] = d
    return dict(momenta=p,coupling=g,fusions=fused_tests,mixed=mixed_tests,
                W=w,R=R,WL=L,WH=H,minors=len(values)-1)


def main():
    a,b,c=T
    p = ((1,0),(0,1),(-1,-1))
    tests = [replay(p,T,[(a,c)]*3+[(b,c)]*3),
             replay(p,T,[(a,b),(b,c),(c,a)]*2)]
    dense = [((2,1,-1),(1,-1,2)), ((0,3,1),(-2,1,1)), ((1,2,-2),(3,1,0)),
             ((2,-3,2),(1,0,-1)), ((3,2,3),(1,-1,2)), ((1,1,-2),(1,0,-1))]
    alpha = ((1,3,2),(3,2,2),(1,1,-1))
    tests.append(replay(((2,-1),(1,2),(-3,-1)),alpha,dense))
    return dict(clifford=check_clifford(),seeds=tests,
                shifted=shifted(((1,0),(0,1),(2,3),(-3,-4)),alpha,dense))


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
