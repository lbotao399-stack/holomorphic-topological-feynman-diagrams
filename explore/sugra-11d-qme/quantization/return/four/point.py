"""Polarized K3,3, fixed flag placement. Two exact checks of each contraction."""
from itertools import combinations, permutations, product
from random import Random
import numpy as np


def parity(order):
    return (-1)**sum(a > b for i,a in enumerate(order) for b in order[i+1:])


def det(a):
    out = 1
    a = a.copy() % prime
    for j in range(len(a)):
        candidates = np.flatnonzero(a[j:,j])
        if not len(candidates):
            return 0
        i = j + candidates[0]
        if i != j:
            a[[i,j]] = a[[j,i]]
            out = -out
        out = int(out * a[j,j] % prime)
        a[j] = a[j]*pow(int(a[j,j]), -1, prime) % prime
        a[j+1:] -= a[j+1:,j,None]*a[j]
        a[j+1:] %= prime
    return out


def solve(a, b):
    d = np.concatenate((a,b), axis=1) % prime
    for j in range(len(a)):
        i = j + np.flatnonzero(d[j:,j])[0]
        d[[j,i]] = d[[i,j]]
        d[j] = d[j]*pow(int(d[j,j]), -1, prime) % prime
        f = d[:,j].copy()
        f[j] = 0
        d = (d - f[:,None]*d[j]) % prime
    return d[:,len(a):]


def subdivide(lengths):
    paths, edges, next_id = [], [], 6
    for (a,b), n in zip(product(range(3),range(3,6)), lengths):
        path = [a] + list(range(next_id,next_id+n-1)) + [b]
        next_id += n-1
        paths.append(list(range(len(edges),len(edges)+n)))
        edges.extend(zip(path, path[1:]))
    b = np.zeros((25,22),dtype=np.int64)
    for i,(u,v) in enumerate(edges):
        b[i,u],b[i,v] = 1,-1
    c = np.zeros((4,25),dtype=np.int64)
    for s,(i,j) in enumerate(product(range(2), repeat=2)):
        for k,sign in [(3*i+j,1),(3*i+2,-1),(6+j,-1),(8,1)]:
            c[s,paths[k]] = sign
    assert not np.any(c@b)
    return edges,paths,b,c


def data(seed):
    rand = Random(seed)
    def rv(shape):
        return np.array([rand.randrange(-6,7) for _ in range(int(np.prod(shape)))]).reshape(shape)
    p = np.zeros((22,5),dtype=np.int64)
    p[6:21] = rv((15,5))
    p[21] = -p.sum(axis=0)
    u = {}
    for i in range(6,22):
        skew = rv((5,5))
        u[i] = (skew - skew.T)@p[i]
        assert not p[i]@u[i]
    u[6] = rv((5,))
    time = np.array([rand.randrange(1,12) for _ in range(25)])
    return p,u,time


def heat(b,c,p,time,check):
    m = (c*time)@c.T
    y = solve(np.vstack([b[:,:-1].T, c*time]), np.vstack([p[:-1],p[:4]]))
    r = c.T@solve(m,c) % prime
    if check:
        a = b[:,:-1]
        inv = np.array([pow(int(x),-1,prime) for x in time])
        lap = a.T@(inv[:,None]*a)
        assert not np.any((y-inv[:,None]*a@solve(lap,p[:-1])) % prime)
        assert det(lap)*int(np.prod(time,dtype=object)) % prime == det(m)
    # Chart dt_24 = 0. Keep U^(-11/2), 4^20 and the scalar heat mass outside.
    h = np.vstack([c*y[:,i] for i in range(5)])[:,:24] % prime
    for cols in combinations(range(24),20):
        if det(h[:,cols]):
            j = list(cols)
            break
    else:
        return y,0
    j += [i for i in range(24) if i not in j]
    z = np.vstack([-solve(h[:,j[:20]],h[:,j[20:]]),np.eye(4,dtype=np.int64)])
    cross = (-r[np.ix_(j,j)]*pow(2,-1,prime)) % prime
    omega = np.empty((4,4,4,4),dtype=np.int64)
    for i,k in product(range(4), repeat=2):
        omega[i,k] = ((z.T*c[i,j])@cross@(c[k,j,None]*z)) % prime
    pf = 0
    for a,d,e,f in permutations(range(4)):
        pf += parity([a,d,e,f])*(
            omega[0,1,a,d]*omega[2,3,e,f]+omega[0,2,a,e]*omega[1,3,d,f]
            +omega[0,3,a,f]*omega[1,2,d,e])
    ans = parity(j)*det(h[:,j[:20]])*int(pf) % prime
    if check:
        direct = 0
        for sel in combinations(range(24),4):
            minor = det(c[:,sel])
            if not minor:
                continue
            rest = [i for i in range(24) if i not in sel]
            i,k,l,n = sel
            wick = r[i,k]*r[l,n]+r[i,l]*r[k,n]+r[i,n]*r[k,l]
            direct += parity(rest+list(sel))*minor*int(wick)*det(h[:,rest])
            direct %= prime
        assert ans == direct*pow(4,-1,prime) % prime
    return y,ans


def orientations(edges,paths,extra):
    # Given the bit at the left end, parity propagates along each path.
    # True denotes X at the first endpoint, gamma at the second.
    for bits in product(range(2),repeat=9):
        flags = []
        for bit,path in zip(bits,paths):
            for i,e in enumerate(path):
                if i:
                    bit ^= int(edges[e][0] in extra)
                flags.append(bit)
        counts = [0]*6
        for bit,(a,b) in zip(flags,edges):
            if a<6:
                counts[a] += bit
            if b<6:
                counts[b] += 1-bit
        if all(x%2==0 for x in counts):
            yield tuple(flags)


epsilon = np.zeros((5,)*5,dtype=np.int64)
for perm in permutations(range(5)):
    epsilon[perm] = parity(perm)


def local_tensors(edges,p,u,y,b,flags,extra,reverse):
    tensors = []
    x_order = []
    for v in range(22):
        inc = list(np.flatnonzero(b[:,v]))
        ext = v >= 6
        types = [int(flags[i] == (edges[i][0] == v)) for i in inc]
        momenta = [-b[i,v]*y[i] for i in inc]
        if ext:
            momenta.append(p[v])
            types.append(int(v not in extra))
        assert not np.any(sum(momenta) % prime)
        labels = inc + ([25+v] if ext else [])
        order = [i for i in range(3) if types[i]]
        if reverse:
            order.reverse()
        x_order += [labels[i] for i in order]
        if order:
            assert len(order)==2
            k = types.index(0)
            q = momenta[k]
            # The coefficient of F on two ordered vectors.
            if reverse:
                a,d = order
                z = np.zeros((5,5,5),dtype=np.int64)
                for ids in product(range(5),repeat=3):
                    z[ids] = (q[ids[a]]*(ids[d]==ids[k])
                              -q[ids[d]]*(ids[a]==ids[k]))
            else:
                tmp = np.einsum('i,jk->ijk',q,np.eye(5,dtype=np.int64))
                z = (tmp - tmp.swapaxes(0,1)).transpose(np.argsort(order+[k]))
        elif reverse:
            # Move the undifferentiated gamma from slot 0 to slot 1.
            z = np.einsum('abcde,b,d->eac',epsilon,momenta[2],momenta[0])
        else:
            z = np.einsum('abcde,b,d->ace',epsilon,momenta[1],momenta[2])
        if ext:
            z = z@u[v]
        tensors.append((inc,z%prime))
    assert sorted(x_order) == list(range(25))+[25+v for v in range(6,22) if v not in extra]
    return parity(x_order),tensors


def multiply(a,b):
    i,x = a
    j,y = b
    common = [s for s in i if s in j]
    out = [s for s in i+j if s not in common]
    z = np.tensordot(x,y,axes=([i.index(s) for s in common],[j.index(s) for s in common]))
    return out,z % prime


def contract(edges,paths,tensors,reverse):
    tensors = tensors.copy()
    # Collapse chains onto the left part, or onto the right in reverse.
    for path in paths:
        steps = [edges[e][1] for e in path[:-1]]
        v = edges[path[-1]][1] if reverse else edges[path[0]][0]
        for i in (steps[::-1] if reverse else steps):
            tensors[v] = multiply(tensors[v],tensors[i])
    # Two different orders for the six remaining trivalent tensors.
    ids = [3,2,5,0,4,1] if reverse else [0,4,1,3,2,5]
    work = tensors[ids[0]]
    for i in ids[1:]:
        work = multiply(work,tensors[i])
    assert not work[0]
    return int(work[1])


def fields(edges,paths,b,p,u,y,extra):
    records = []
    for flags in orientations(edges,paths,extra):
        def term(reverse):
            sign,tensors = local_tensors(edges,p,u,y,b,flags,extra,reverse)
            return sign*contract(edges,paths,tensors,reverse) % prime
        value = term(False)
        assert value == term(True)
        records.append(int(value))
    assert len(records)==16
    return records


if __name__ == '__main__':
    lengths = [3,3,3,3,3,3,3,2,2]
    edges,paths,b,c = subdivide(lengths)
    p,u,time = data(11)
    print('lengths',lengths,'times',time.tolist())
    for prime in [1009,1013]:
        y,heat_factor = heat(b,c,p,time,True)
        print('prime, U, heat polynomial',prime,det((c*time)@c.T),heat_factor)
        assert heat_factor == {1009:789,1013:745}[prime]
        for w in range(1,16,2):
            extra = set(range(6,6+w))
            tests = {**u, **{v:(u[v] + np.arange(5)) for v in extra if v != 6}}
            records = fields(edges,paths,b,p,tests,y,extra)
            print('forms',w,'terms',records)
            total = sum(records)%prime
            print('sum, product',total,heat_factor*total%prime)
            if w==1:
                assert heat_factor*total%prime == {1009:757,1013:445}[prime]
            assert fields(edges,paths,b,p,{**tests,6:p[6]},y,extra) == [0]*16
