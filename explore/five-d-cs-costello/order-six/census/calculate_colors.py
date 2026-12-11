"""Archive every original six-loop color and all four-loop quadratic placements."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import argparse
import json
import subprocess
import tempfile
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WORDS = [((0,)+p,) for p in permutations((1,2,3))]+[((0,j),tuple(k for k in range(1,4) if k!=j)) for j in range(1,4)]


def calculate(graphs, n, decorated, executable):
    first_per_core = {}
    if n == 14:
        for i, graph in enumerate(graphs): first_per_core.setdefault(graph['core'], i)
    controls = set(first_per_core.values()) if n == 14 else set(range(len(graphs)))
    lines = [str(len(graphs))]
    for i, graph in enumerate(graphs):
        edges = [(a,b) for chain in graph['chains'] for a,b in zip(chain,chain[1:])]
        lines.append(f'{n} {len(edges)} {int(decorated)} {int(i in controls)}')
        lines.extend(f'{a} {b}' for a,b in edges)
    completed = subprocess.run([str(executable)], input='\n'.join(lines)+'\n', text=True, capture_output=True, check=True)
    tensors = []
    expected = 1+len(list(combinations(range(n),2))) if decorated else 1
    for index,line in enumerate(completed.stdout.splitlines()):
        entries=list(map(int,line.split()))
        assert entries.pop(0)==index and len(entries)==90*expected
        rows=[]
        for p in range(expected):
            tensor=[]
            for w,word in enumerate(WORDS):
                ranks=[[j-1,entries[90*p+10*w+j]] for j in range(10) if entries[90*p+10*w+j]]
                if ranks: tensor.append({'trace':[list(c) for c in word],'rank_coefficients':ranks})
            rows.append(tensor)
        record={'graph':index,'bare':rows[0]}
        if decorated:
            record['one_order_two']=[{'vertex':v,'tensor':rows[0]} for v in range(n)]
            record['two_order_one']=[{'vertices':list(pair),'tensor':row} for pair,row in zip(combinations(range(n),2),rows[1:])]
        tensors.append(record)
    assert len(tensors)==len(graphs)
    return tensors, len(controls)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');args=parser.parse_args()
    source=HERE/'original_colors.cpp'
    four_path=ROOT/'deepen/o3/higher_orders/four-loop-graphs.json'
    six_path=HERE/'graphs_10.json'
    four=json.loads(four_path.read_text());six=json.loads(six_path.read_text())
    with tempfile.TemporaryDirectory(prefix='original-six-loop-colors-') as directory:
        executable=Path(directory)/'colors'
        subprocess.run(['g++','-O3','-std=c++17',str(source),'-o',str(executable)],check=True)
        six_colors,six_controls=calculate(six,14,False,executable)
        print('PASS six-loop original tensors',len(six_colors),'full fundamental-index controls',six_controls,flush=True)
        four_colors,four_controls=calculate(four,10,True,executable)
        print('PASS quadratic four-loop original tensors',len(four_colors)*55,'full fundamental-index bare controls',four_controls,flush=True)
    sys.path.insert(0,str(ROOT/'deepen/o3/code'))
    import ribbon
    for graph,data in zip(four,four_colors):
        edges=[(a,b) for chain in graph['chains'] for a,b in zip(chain,chain[1:])]
        raw=ribbon.colour_weight(10,edges,list(range(6,10)))
        expected={word:{power:int(c) for power,c in ranks.items()} for word,ranks in raw.items() if not any(len(c)==1 for c in word)}
        actual={tuple(map(tuple,row['trace'])):dict(row['rank_coefficients']) for row in data['bare']}
        assert actual==expected
    six_nonzero=sum(bool(row['bare']) for row in six_colors)
    four_pair_nonzero=sum(bool(row['tensor']) for graph in four_colors for row in graph['two_order_one'])
    hashes={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),source,four_path,six_path,ROOT/'deepen/o3/code/ribbon.py')}
    outputs={HERE/'six_loop_colors.json':six_colors,HERE/'four_loop_quadratic_colors.json':four_colors}
    receipt={'pass':True,'scope':'Full original tensors at arbitrary traceless external matrices; no momentum evaluation, scalar integral, or i6 coefficient inferred.','six_loop_graphs':len(six),'six_loop_nonzero_color_tensors':six_nonzero,'six_loop_zero_color_tensors':len(six)-six_nonzero,'six_loop_full_fundamental_index_controls':six_controls,'six_loop_boundary_orientations':len(six)*(1<<14),'six_loop_control_orientations':six_controls*(1<<14),'four_loop_one_order_two_placements':500,'four_loop_two_order_one_placements':2250,'four_loop_nonzero_two_order_one_tensors':four_pair_nonzero,'four_loop_full_fundamental_index_bare_controls':four_controls,'four_loop_all_adjacent_scalar_pairing_controls':50*13*(1<<10),'all_fifty_original_trace_contraction_regressions':True,'rank_powers_retained':list(range(-1,9)),'input_sha256':hashes}
    for path,data in outputs.items():
        content=json.dumps(data,separators=(',',':'),sort_keys=True)+'\n'
        receipt[path.name+'_sha256']=sha256(content.encode()).hexdigest()
        if args.write:path.write_text(content)
        else:assert path.read_text()==content
    content=json.dumps(receipt,indent=2,sort_keys=True)+'\n';path=HERE/'color_verification.json'
    if args.write:path.write_text(content)
    else:assert path.read_text()==content
    print(json.dumps(receipt,indent=2,sort_keys=True),flush=True)

if __name__=='__main__':main()
