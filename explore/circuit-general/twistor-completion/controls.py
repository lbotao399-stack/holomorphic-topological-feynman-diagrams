"""Independent integer-arithmetic, pivot, source and archived-kernel controls."""
from argparse import ArgumentParser
import ctypes
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np
from flint import fmpz_mat

from complete import HERE, input_cases, SeriesReduction, reconstruct, coefficient_certificate, inspect
from fast_sample import CoreSampler, VectorSampler, SingularSampleError, supported, instruction_set


def determinant_library():
    # Reuse exactly the production lane elimination; give it explicit matrices
    # to exercise disjoint pivot paths and singular lanes independently.
    elimination = (HERE / "vector_determinants.inc").read_text()
    elimination = elimination[elimination.index("std::fill(determinants.begin()") :]
    source = """
#include <cstdint>
#include <vector>
#include <algorithm>
using word=std::uint64_t;
""" + (HERE / "vector_field.h").read_text() + """
extern "C" void products(int count,const word* left,const word* right,word prime,word* out) {
    lanes vp=_mm512_set1_epi64(prime),vm=_mm512_set1_epi64((word(1)<<31)-1);
    lanes vc=_mm512_set1_epi64((word(1)<<31)-prime);
    for (int start=0;start<count;start+=8) {
        alignas(64) word a[8]={},b[8]={},result[8];
        for(int j=0;j<8 && start+j<count;++j){a[j]=left[start+j];b[j]=right[start+j];}
        _mm512_store_si512(result,vmul(_mm512_load_si512(a),_mm512_load_si512(b),vp,vm,vc));
        for(int j=0;j<8 && start+j<count;++j)out[start+j]=result[j];
    }
}
extern "C" void determinants_test(int count,int dimension,const word* input,word prime,word* out) {
    int groups=(count+7)/8;
    lanes vp=_mm512_set1_epi64(prime),vm=_mm512_set1_epi64((word(1)<<31)-1);
    lanes vc=_mm512_set1_epi64((word(1)<<31)-prime);
    lanes vone=_mm512_set1_epi64(1),vzero=_mm512_setzero_si512();
    std::vector<lanes> matrices(dimension*dimension*groups),determinants(groups);
    std::vector<lanes> pivots(groups),inverse_pivots(groups),pivot_prefix(groups+1);
    for(int entry=0;entry<dimension*dimension;++entry)for(int group=0;group<groups;++group){
        alignas(64)word a[8]={};
        for(int j=0;j<8;++j){int row=group*8+j;
            a[j]=row<count?input[row*dimension*dimension+entry]:(entry/dimension==entry%dimension);}
        matrices[entry*groups+group]=_mm512_load_si512(a);
    }
""" + elimination + """
    for(int group=0;group<groups;++group){alignas(64)word values[8];
        _mm512_store_si512(values,determinants[group]);
        for(int j=0;j<8 && group*8+j<count;++j)out[group*8+j]=values[j];}
}
"""
    backend = instruction_set()
    digest = sha256(source.encode() + (HERE / "avx2_compat.h").read_bytes()
                    + backend.encode()).hexdigest()
    target = Path(tempfile.gettempdir()) / ("htk_vector_controls_" + digest[:20])
    target.with_suffix(".cpp").write_text(source)
    if not target.with_suffix(".so").exists():
        flags = ["-mavx512f", "-mavx512dq"] if backend == "avx512" else ["-mavx2"]
        subprocess.run(["g++", "-O3", "-std=c++17", "-fPIC", "-shared", *flags,
                        "-I", str(HERE), "-Wno-ignored-attributes", str(target.with_suffix(".cpp")),
                        "-o", str(target.with_suffix(".so"))], check=True, capture_output=True, text=True)
    library = ctypes.CDLL(str(target.with_suffix(".so")))
    pointer = ctypes.POINTER(ctypes.c_uint64)
    library.products.argtypes = [ctypes.c_int, pointer, pointer, ctypes.c_uint64, pointer]
    library.determinants_test.argtypes = [ctypes.c_int, ctypes.c_int, pointer, ctypes.c_uint64, pointer]
    return library


def pointer(array):
    return array.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))


def arithmetic_controls():
    if not supported():
        raise RuntimeError("These optional vector implementation controls require AVX2 or AVX-512.")
    library = determinant_library()
    generator = random.Random(186927)
    products = determinants = 0
    digest = sha256()
    # The final modulus tests the exact upper bound on c; primality is irrelevant
    # for multiplication. Determinant inverses below use prime moduli only.
    for prime in (2147483647, 2147483629, 2147483587, 2**31-32767):
        boundary = (0, 1, 2, 32767, prime//2, prime-2, prime-1)
        pairs = [(a,b) for a in boundary for b in boundary]
        pairs += [(generator.randrange(prime), generator.randrange(prime)) for _ in range(4096)]
        left, right = (np.asarray([row[j] for row in pairs], dtype=np.uint64) for j in range(2))
        result = np.empty(len(pairs), dtype=np.uint64)
        library.products(len(pairs), pointer(left), pointer(right), prime, pointer(result))
        expected = np.asarray([(a*b)%prime for a,b in pairs], dtype=np.uint64)
        if not np.array_equal(result, expected):
            raise ArithmeticError("The vector folds differ from unrestricted Python integer remainder.")
        products += len(pairs)
        digest.update(result.tobytes())
    for prime in (2147483647, 2147483629, 2147483587):
        for size in (1, 2, 3, 5, 9, 11):
            cases = []
            for k in range(67):
                matrix = [[generator.randrange(prime) for _ in range(size)] for _ in range(size)]
                if k % 5 == 0:
                    matrix = [[int(i==j) for j in range(size)] for i in range(size)]
                    matrix = matrix[k % size:] + matrix[:k % size]
                elif k % 5 == 1:
                    matrix[k % size] = [0]*size
                elif k % 5 == 2 and size > 1:
                    matrix[0][0] = 0
                    matrix[-1][0] = 1
                elif k % 5 == 3 and size > 1:
                    matrix[0] = matrix[-1][:]
                cases.append(matrix)
            data = np.asarray(cases, dtype=np.uint64)
            result = np.empty(len(cases), dtype=np.uint64)
            library.determinants_test(len(cases), size, pointer(data), prime, pointer(result))
            expected = np.asarray([int(fmpz_mat(matrix).det())%prime for matrix in cases], dtype=np.uint64)
            if not np.array_equal(result, expected):
                raise ArithmeticError("Independent lane pivots differ from exact integer determinants.")
            determinants += len(cases)
            digest.update(result.tobytes())
    return {"full_integer_products": products, "independent_integer_determinants": determinants,
            "arithmetic_output_sha256": digest.hexdigest(), "singular_and_permuted_lanes": True,
            "padding_tested": True}


def circuit_controls():
    generator = random.Random(18367)
    digest = sha256()
    count = 0
    cases = {i:(graph,sources) for name,i,graph,sources in input_cases() if name == "twistor"}
    for index, (graph, sources) in cases.items():
        reduction = SeriesReduction(graph, sources)
        scalar, vector = CoreSampler(reduction, threads=1), VectorSampler(reduction, threads=1)
        points = np.asarray([[generator.randrange(1,32768) for _ in reduction.chains]
                             for _ in range(3)], dtype=np.int64)
        for prime in (2147483647, 2147483629, 2147483587):
            expected, value = scalar.samples(points,prime), vector.samples(points,prime)
            if not np.array_equal(expected,value):
                raise ArithmeticError(f"Original scalar and vector samplers differ at graph {index}.")
            count += len(points)
            digest.update(value.tobytes())
    reduction = SeriesReduction(*cases[58])
    prime = 2147483647
    cycles = reduction.core_cycles
    def gram(t):
        return fmpz_mat([[sum(value*c[i]*c[j] for value,c in zip(t,cycles))
                          for j in range(reduction.n)] for i in range(reduction.n)])
    times = [1]*len(cycles)
    times[0] = 0
    constant = int(gram(times).det())%prime
    times[0] = 1
    linear = (int(gram(times).det())-constant)%prime
    singular = -constant*pow(linear,-1,prime)%prime
    conductances = np.ones((1,len(cycles)),dtype=np.int64)
    conductances[0,0] = pow(singular,-1,prime)
    for sampler in (CoreSampler(reduction,threads=1), VectorSampler(reduction,threads=1)):
        try:
            sampler.samples(conductances,prime)
        except SingularSampleError as error:
            if error.indices != (0,):
                raise
        else:
            raise ArithmeticError("A singular core was accepted.")
        try:
            sampler.samples(np.zeros_like(conductances),prime)
        except ValueError:
            pass
        else:
            raise ArithmeticError("Zero conductances were accepted.")
    return {"complete_census_graphs":len(cases), "independent_scalar_residues":count,
            "source_complete_residue_sha256":digest.hexdigest(),
            "singular_core_rejected":True, "zero_conductance_rejected":True}


def archived_control():
    graph,sources = next((g,s) for name,i,g,s in input_cases() if name == "twistor" and i == 58)
    reduction = SeriesReduction(graph,sources)
    values,primes = reconstruct(reduction,coefficient_certificate(reduction),threads=1)
    payload = gzip.decompress((HERE.parent / "twistor-linear-height/case_058.txt.gz").read_bytes())
    if values != list(map(int,payload.splitlines())):
        raise ArithmeticError("The full new reconstruction differs from all archived coefficients.")
    record = inspect(58,reduction,values,primes)
    if record != json.loads((HERE.parent / "twistor-linear-height/case_058.json").read_text()):
        raise ArithmeticError("The complete original graph58 certificate changed.")
    return {"index":58,"all_coefficient_slots":len(values),"integer_sha256":sha256(payload).hexdigest(),
            "all_original_certificate_fields_equal":True,"channels":record["channels"]}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    record = {"arithmetic":arithmetic_controls(),"circuit":circuit_controls(),
              "complete_archived_kernel":archived_control()}
    target = HERE / "controls.json"
    if args.write:
        target.write_text(json.dumps(record,indent=2)+"\n")
    elif record != json.loads(target.read_text()):
        raise ArithmeticError("The independent control certificate changed.")
    print(json.dumps(record,indent=2),flush=True)
