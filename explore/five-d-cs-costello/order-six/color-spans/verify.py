"""Exact two-edge cut pruning, cyclic colors, and independence certificates at order six."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpq_mat, fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
ORDER = HERE.parent
for directory in ('bubbles','k4','six-core'):
    sys.path.insert(0,str(ORDER/directory))
import reduce
import original
import classify

G = reduce.graphs
PRIME = 1000000007
EXCLUDED = set(range(3)) | set(original.IDS) | classify.IDS
assert EXCLUDED == set(range(62)) | set(range(286,289)) | set(range(383,386))
SLOTS = [p for p in permutations(range(4)) if reduce.old.key(p)==p]
POINTS = 12

def setup(i):
    edges = [(a,b) for chain in G[i]['chains'] for a,b in zip(chain,chain[1:])]
    chords, cycles = reduce.old.cycle_basis(edges)
    rows = [[int(a==v)-int(b==v) for a,b in edges] for v in range(13)]
    if fmpz_mat(rows+cycles).det()<0:
        cycles[0] = [-x for x in cycles[0]]
    assert fmpz_mat(rows)*fmpz_mat(cycles).transpose()==fmpz_mat(13,6)
    cols = [j for j in range(19) if j not in chords]
    tree = fmpz_mat([[r[j] for j in cols] for r in rows])
    inverse = tree.inv()
    flow = [[int(inverse[cols.index(j),v]) if j in cols else 0 for j in range(19)] for v in range(10,13)]
    assert fmpz_mat(rows)*fmpz_mat(flow).transpose()==fmpz_mat([[int(j+10==i) for j in range(3)] for i in range(13)])
    return edges,cycles,flow

def times(i,j):
    rng = Random(100*i+j)
    return [rng.randrange(2,100000) for e in range(19)]

def read(path):
    rows = defaultdict(dict)
    stream = Path(path).read_bytes()
    archived = json.loads((ORDER/'bubbles/reduction.json').read_text())['remaining_stream_sha256']
    assert sha256(stream).hexdigest()==archived
    for line in stream.splitlines():
        i,p,terms = json.loads(line)
        if i not in EXCLUDED:
            row = [F(0)]*4
            for k,c in terms:
                row[k//2] = F(c)
            rows[i][tuple(p)] = row
    return rows

def partner(i,j):
    # A matching on four slots is determined by the partner of slot zero.
    return i+j if i*j==0 else 6-i-j

def colors(rows):
    """Rebuild all rank vectors from three cyclic trace weights per target."""
    effective = defaultdict(lambda:[[F(0)]*4 for _ in range(4)])
    raw = json.loads((ORDER/'census/six_loop_colors.json').read_text())
    for i,record in enumerate(raw):
        assert record['graph']==i
        if not record['bare']:
            continue
        j,pairs = reduce.moves(i)
        if j in EXCLUDED:
            continue
        by_word = {}
        for term in record['bare']:
            if len(term['trace'])==1:
                word, = term['trace']
                assert sorted(word)==[0,1,2,3] and word[0]==0
                by_word[tuple(word)] = dict(term['rank_coefficients'])
            else:
                assert all(0<len(w)<4 for w in term['trace'])
        for word,coef in by_word.items():
            assert by_word[(0,*word[:0:-1])]==coef
            if word[1]>word[3]:
                continue
            for sigma,c in reduce.expand(range(4),pairs):
                k = partner(sigma.index(word[0]),sigma.index(word[2]))
                for power,n in coef.items():
                    assert power in (0,2,4,6)
                    effective[j][k][power//2] += reduce.old.sign(sigma)*c*n/G[i]['aut']
    rebuilt = {}
    for i,weights in effective.items():
        out = defaultdict(lambda:[F(0)]*4)
        for p in SLOTS:
            a = partner(p.index(0),p.index(2))
            b = partner(p.index(1),p.index(2))
            rep,sgn = reduce.canonical(i,p)
            if not sgn:
                continue
            for k in range(4):
                out[rep][k] += sgn*reduce.old.sign(p)*(weights[a][k]-weights[b][k])
        nz = {p:w for p,w in out.items() if any(w)}
        if nz:
            rebuilt[i] = nz
    assert rebuilt==rows

def partitions(edges,cycles):
    """Find all separating pairs by equal oriented cycle columns, then recover the split."""
    classes = defaultdict(list)
    for j,c in enumerate(zip(*cycles)):
        assert any(c)
        classes[min(c,tuple(-x for x in c))].append(j)
    split = set()
    for group in classes.values():
        for e,f in combinations(group,2):
            found = {10}
            while True:
                n = len(found)
                for k,(a,b) in enumerate(edges):
                    if k!=e and k!=f and (a in found or b in found):
                        found.update((a,b))
                if len(found)==n:
                    break
            assert n<14
            marks = sorted(x-10 for x in found if x>=10)
            if len(marks)==2:
                split.add(marks[1])
    return split

def generate(path,ids):
    cuts = {}
    with open(path,'w') as out:
        print(POINTS,file=out)
        for p in SLOTS:
            print(*p,file=out)
        for i in ids:
            edges,cycles,flow = setup(i)
            cuts[i] = partitions(edges,cycles)
            print(i,file=out)
            for r in cycles+flow:
                print(*r,file=out)
            for j in range(POINTS):
                print(*times(i,j),file=out)
    return cuts

def mod(x):
    return int(x.numerator)*pow(int(x.denominator),-1,PRIME)%PRIME

def check(i,values):
    edges,_,_ = setup(i)
    for p,v in zip(SLOTS,values):
        raw,_ = original.density(edges,list(map(F,times(i,0))),[original.P[r] for r in p])
        assert mod(raw)==v

def analyze(rows,cuts,output,emit):
    counts = Counter()
    ranks = Counter()
    gaps = {}
    digest = sha256()
    with open(output) as source:
        for i,record in rows.items():
            samples = []
            for j in range(POINTS):
                idx,k,*values = map(int,source.readline().split())
                assert (i,j,len(values))==(idx,k,len(SLOTS))
                samples.append(values)
            if i in (62,70,426):
                check(i,samples[0])
                counts['fraction_controls'] += len(SLOTS)
            active = [p for p in SLOTS if partner(p.index(0),p.index(1)) not in cuts[i]]
            assert [p for p,v in zip(SLOTS,zip(*samples)) if any(v)]==active
            counts['sampled_density_values'] += POINTS*len(SLOTS)
            counts['cut_graphs'] += bool(cuts[i])
            doubled = sum(len(ch)==4 for ch in G[i]['chains'])
            counts['cut_graphs_without_double_chain'] += bool(cuts[i]) and not doubled
            counts['input_densities'] += len(record)
            counts['input_coefficients'] += sum(sum(map(bool,w)) for w in record.values())
            keep = {p:w for p,w in record.items() if p in active}
            assert keep
            counts['removed_without_double_chain'] += (len(record)-len(keep))*(not doubled)
            counts['output_densities'] += len(keep)
            counts['graphs'] += 1
            counts['output_coefficients'] += sum(sum(map(bool,w)) for w in keep.values())
            for p,w in sorted(keep.items()):
                terms = [[2*k,str(c)] for k,c in enumerate(w) if c]
                line = json.dumps([i,p,terms],separators=(',',':'))+'\n'
                digest.update(line.encode())
                if emit:
                    emit.write(line)
            indices = [SLOTS.index(p) for p in keep]
            values = nmod_mat([[row[k] for k in indices] for row in samples],PRIME)
            weights = nmod_mat([[mod(x) for x in w] for w in keep.values()],PRIME)
            rank = (values*weights).rank()
            assert rank==fmpq_mat([[str(x) for x in w] for w in record.values()]).rank()
            assert rank in (1,2)
            ranks[rank] += 1
            counts['colored_dimension'] += rank
            uncolored = values.rank()
            counts['uncolored_lower_bound'] += uncolored
            if uncolored<len(keep):
                gaps[i] = len(keep)-uncolored
        assert not source.readline()
    return dict(counts=dict(counts),colored_dimension_histogram=dict(ranks),
                uncolored_upper_minus_lower=gaps,output_sha256=digest.hexdigest(),
                values_sha256=sha256(Path(output).read_bytes()).hexdigest())

def replay(path,emit=None):
    rows = read(path)
    colors(rows)
    with TemporaryDirectory() as temp:
        base = Path(temp)
        inp,output,exe = [base/name for name in ('input','output','values')]
        cuts = generate(inp,rows)
        subprocess.run(['g++','-std=c++17','-O3',str(HERE/'values.cpp'),'-o',str(exe)],check=True)
        with inp.open() as source,output.open('w') as target:
            subprocess.run([str(exe)],stdin=source,stdout=target,check=True)
        result = analyze(rows,cuts,output,emit)
    result['input_sha256'] = sha256(Path(path).read_bytes()).hexdigest()
    return result

if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream',type=Path)
    parser.add_argument('--emit',type=Path)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    if args.emit:
        with args.emit.open('w') as out:
            result = replay(args.stream,out)
    else:
        result = replay(args.stream)
    text = json.dumps(result,sort_keys=True,indent=2)+'\n'
    path = HERE/'counts.json'
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(text,end='')
