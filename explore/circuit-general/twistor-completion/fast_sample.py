"""Optional exact integer AVX-512/AVX2 sampler, retaining the scalar fallback."""
import ctypes
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "series-fibres"))
from core_sample import CoreSampler, SingularSampleError
from product_cubature import compressed_rule


@lru_cache(maxsize=1)
def supported():
    cpu = Path("/proc/cpuinfo")
    return cpu.exists() and "avx2" in cpu.read_text()


@lru_cache(maxsize=1)
def instruction_set():
    cpu = Path("/proc/cpuinfo")
    flags = cpu.read_text() if cpu.exists() else ""
    if all(flag in flags for flag in ("avx512f", "avx512dq")):
        return "avx512"
    if "avx2" in flags:
        return "avx2"
    raise RuntimeError("AVX2 or AVX-512 integer instructions are required.")


@lru_cache(maxsize=1)
def library():
    paths = [HERE / name for name in ("fast_sample.cpp", "vector_field.h", "avx2_compat.h", "vector_nodes.inc",
                                     "vector_determinants.inc", "vector_sum.inc")]
    backend = instruction_set()
    digest = hashlib.sha256(backend.encode() + b"".join(path.read_bytes() for path in paths)).hexdigest()[:24]
    target = Path(tempfile.gettempdir()) / ("htk_twistor_vector_" + digest + ".so")
    if not target.exists():
        compiler = shutil.which("g++") or shutil.which("clang++")
        if not compiler:
            raise RuntimeError("A C++17 compiler is required.")
        temporary = target.with_suffix("." + str(os.getpid()) + ".tmp.so")
        flags = ["-mavx512f", "-mavx512dq"] if backend == "avx512" else ["-mavx2"]
        command = [compiler, "-O3", "-std=c++17", "-fPIC", "-shared", "-fopenmp",
                   *flags, "-Wno-ignored-attributes",
                   str(paths[0]), "-o", str(temporary)]
        subprocess.run(command, check=True, capture_output=True, text=True)
        os.replace(temporary, target)
    value = ctypes.CDLL(str(target))
    pointer = ctypes.POINTER(ctypes.c_int64)
    value.htk_core_samples.argtypes = [
        ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        pointer, ctypes.c_uint64, pointer, pointer, pointer, ctypes.POINTER(ctypes.c_int),
        pointer, ctypes.c_uint64, ctypes.c_int, pointer, pointer, ctypes.c_int, ctypes.c_int, pointer]
    value.htk_core_samples.restype = ctypes.c_int
    return value


class VectorSampler(CoreSampler):
    def __init__(self, reduction, **kwargs):
        super().__init__(reduction, **kwargs)
        self.tensor_node_count = self.node_count
        self.compressed_cubature = (compressed_rule(self.dimensions,len(reduction.chains)-1)
                                   if self.gauss_order == 3 and not self.fraction_moments else None)
        if self.compressed_cubature is not None:
            if self.compressed_cubature["tensor_nodes"] != self.tensor_node_count:
                raise ArithmeticError("The exact subrule does not match the original tensor geometry.")
            self.node_count = len(self.compressed_cubature["nodes"])

    def _data(self, prime):
        if prime in self._cache:
            return self._cache[prime]
        data = super()._data(prime)
        if self.compressed_cubature is None:
            return data
        nodes = data[-2].reshape(self.tensor_node_count,len(self.interiors))
        selected = np.ascontiguousarray(nodes[[index for index,_ in self.compressed_cubature["nodes"]]].ravel(),dtype=np.int64)
        weights = np.ascontiguousarray([
            value.numerator*pow(value.denominator,-1,prime)%prime
            for _,value in self.compressed_cubature["nodes"]],dtype=np.int64)
        if len(weights) != self.node_count:
            raise ArithmeticError("The exact signed orbit cubature has the wrong number of nodes.")
        result = (*data[:-2],selected,weights)
        self._cache[prime] = result
        return result

    def samples(self, points, prime):
        if not supported() or not 2**31 - 32767 <= prime < 2**31:
            return super().samples(points, prime)
        if not isinstance(prime, (int, np.integer)) or not self.accepts_prime(prime):
            raise ValueError("The original exact cubature must split at the prime.")
        raw = np.asarray(points)
        if raw.ndim != 2 or raw.shape[1] != len(self.reduction.chains):
            raise ValueError("One conductance is required per original series chain.")
        if not np.issubdtype(raw.dtype, np.integer):
            return super().samples(points, prime)
        values = np.ascontiguousarray(raw % prime, dtype=np.int64)
        if np.any(values == 0):
            raise ValueError("Conductances must be nonzero modulo the prime.")
        columns = 1 + len(self.interiors) if self.fraction_moments else 1
        shape = (len(values), columns) if self.fraction_moments else len(values)
        output = np.empty(shape, dtype=np.int64)
        if not len(values):
            return output
        if self.reduction.zero:
            output.fill(0)
            return output
        cycles, last_flow, source, block_chains, lift, factor, nodes, weights = self._data(prime)
        def pointer(array):
            return array.ctypes.data_as(ctypes.POINTER(ctypes.c_int64))
        status = library().htk_core_samples(
            len(values), self.reduction.n, self.reduction.H, len(self.reduction.chains),
            len(self.block_chains), self.reduction.gauge, pointer(values), int(prime),
            pointer(cycles), pointer(last_flow), pointer(source),
            block_chains.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), pointer(lift), factor,
            self.node_count, pointer(nodes), pointer(weights), self.threads, columns, pointer(output))
        if status:
            raise ArithmeticError("The vector evaluator rejected validated data.")
        failed = np.flatnonzero((output[:, 0] if self.fraction_moments else output) < 0)
        if len(failed):
            raise SingularSampleError(failed)
        return output

    samples_reciprocal = samples
