"""Four-loop odd marks, permutation characters and the complete order-five sum."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
import json

BASE = Path(__file__).resolve().parents[2] / 'explore/five-d-cs-costello/order-six'
PERMS = list(permutations(range(4)))
K = ((0, 2, 1, 3), (0, 3, 2, 1), (0, 1, 3, 2))


def read(path):
    return json.loads((BASE / path).read_text())


def sign(w):
    return (-1)**sum(a>b for i,a in enumerate(w) for b in w[i+1:])


def cyclic(w):
    i = w.index(min(w))
    return tuple(w[i:] + w[:i])


def reverse(w):
    return (0, w[3], w[2], w[1])


def dimensions(limit=32):
    fs, fm, fk = [Counter() for _ in range(3)]
    classes = Counter()
    for p in PERMS:
        fixed = sum(i==p[i] for i in range(4))
        fixed2 = sum(i==p[p[i]] for i in range(4))
        trace = ((fixed-1)**2 - (fixed2-1)) // 2
        matching = odd = 0
        for word in K:
            image = cyclic([p[i] for i in word])
            matching += image in (word, reverse(word))
            odd += (image == word) - (image == reverse(word))
        classes[fixed,fixed2,sign(p),trace,matching,odd] += 1
        # det(I-t M) for M = wedge^2(standard dimension three).
        sym = Counter({0: 1})
        for i in range(2*limit+2):
            if i:
                sym[i] = trace*(sym[i-1]-sym[i-2])+sym[i-3]
            fs[i] += sign(p)*sym[i]
            fm[i] += sign(p)*sym[i]*matching
            fk[i] += sign(p)*sym[i]*odd
    results = []
    for h in range(1, limit+1):
        assert fs[2*h] == 24*((h*h+3)//12)
        assert fm[2*h] == fk[2*h+1] == 24*((h+1)**2//4)
        results.append([h,(2*h*fm[2*h]-fs[2*h])//24,h*fk[2*h+1]//24])
    table = read('tensor/even.json')['bounds_h_even_odd']
    assert results[:len(table)] == table
    return dict(characters=[list(k)+[v] for k,v in sorted(classes.items())],
                checked_through=limit, first_three=results[:3], last=results[-1])


def mark_channels(row):
    # One odd vertex per placement. Every inverse scalar subtraction hits
    # a commutator in a loopless graph and vanishes.
    edges = [e for chain in row['chains'] for e in zip(chain,chain[1:])]
    assert len(edges)==13
    slots = [[] for _ in range(10)]
    for i,(v,w) in enumerate(edges):
        assert v!=w
        slots[v].append(2*i)
        slots[w].append(2*i+1)
    for i in range(4):
        slots[6+i].append(26+i)
    dual = [a^1 if a<26 else a for a in range(30)]
    answers = [Counter() for _ in range(10)]
    for mask in range(1<<10):
        step = [-1]*30
        for v,(i,j,k) in enumerate(slots):
            if mask>>v & 1:
                j,k = k,j
            step[dual[i]],step[dual[j]],step[dual[k]] = j,k,i
        empty, words = 0, []
        for i in range(30):
            if step[i] == -1:
                continue
            w = []
            while step[i]!=-1:
                if i>=26:
                    w.append(i-26)
                step[i],i = -1,step[i]
            if w:
                words.append(cyclic(w))
            else:
                empty += 1
        if any(len(w)==1 for w in words):
            continue
        key = tuple(sorted(words)), empty
        s = (-1)**mask.bit_count()
        for v,tensor in enumerate(answers):
            tensor[key] += -s if (mask>>v & 1) else s
    for tensor in answers:
        support = set()
        for (words,d),weight in tensor.items():
            if weight:
                assert len(words)==1 and d in (2,4)
                assert tensor[(reverse(words[0]),),d] == -weight
                support.add(d)
        yield tuple(sorted(support))


def marks():
    rows = read('census/graphs_6.json')
    assert len(rows)==50
    count = Counter(k for row in rows for k in mark_channels(row))
    assert sum(count.values())==500
    return [[list(key),v] for key,v in sorted(count.items())]


def grid():
    rows = read('tensor/even.json')['marked_rows_rank_two_four']
    theta = read('../order-five/known_terms.json')['total']
    old = read('../order-five/assembly.json')['four_loop_total_divided_by_pi_squared']
    checks = 0
    for n in range(4,9):
        for t in (0,1):
            k2 = -Q(3*n*n+10,20)
            k3 = -Q(2*n*n+5,30)
            k4 = Q(1,24)+n**2*(Q(1102559,5443200)-Q(35701,1935360)*t)+n**4*(Q(4216,212625)-Q(130727,92897280)*t)
            k5 = Q(1,120)+n**2*(Q(64649,21288960)*t-Q(98477,3991680))+n**4*(Q(53281,3402000)-Q(130727,92897280)*t)
            scales = {'3':k3,'2+1':k2,'1+1+1':-Q(n*n,4)}
            base = defaultdict(Q)
            for label,part in theta.items():
                for words,d,(i,j,k),num,den in part['coefficients']:
                    assert len(words)==1 and i+j+k==5 and 0<=d<=2
                    base[tuple(words[0]),j,k] += Q(num,den)*Q(n)**d*scales[label]
            A,B = [sum(n**(2+2*i)*(Q(r[m][0])+t*Q(r[m][1]))
                       for i,r in enumerate(rows)) for m in (0,1)]
            detector = sum(n**int(d)*(Q(a)+t*Q(b)) for d,(a,b) in old.items())
            # Word 0123 is the negative term of K2.
            assert A*(1-3**4)+B*(1-3**2)==detector
            for y in range(6):
                for z in range(6-y):
                    momenta = [(1,0),(0,1),(-z,y),(z-1,-1-y)]
                    def det(i,j):
                        a,b = momenta[i]
                        c,d = momenta[j]
                        return a*d-b*c
                    out = defaultdict(Q)
                    for (word,j,k),weight in base.items():
                        out[word] += weight*y**j*z**k
                    for p in PERMS:
                        left,right = det(*p[:2]),det(*p[2:])
                        for i,weight in enumerate((k5,k4,k2*k3)):
                            out[cyclic(p)] += sign(p)*left**i*right**(5-i)*weight
                    u,v,w = 1+y-z,1+y+z,-1+y+z
                    for word,(r,s,b) in zip(K,[(u,v,w),(-v,w,u),(-w,u,v)]):
                        val = r*(A*(s**4-b**4)+B*r*r*(s*s-b*b))
                        out[word] += val
                        out[reverse(word)] -= val
                    assert len(out)==6 and not any(out.values()), (n,t,y,z,out)
                    checks += len(out)
    return checks


if __name__ == '__main__':
    print(json.dumps(dict(permutations=dimensions(), fifth_word_comparisons=grid(),
                          support_after_stripping_one_odd_factor=marks()),indent=2))
