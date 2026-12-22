"""Exact blocked rank mod 251. Read raw row-major uint8 rows of width 8192.

Use CPU NumPy with ordinary IEEE binary32 dot products, e.g. OpenBLAS.
Represent residues by -125,...,125. Every inner dimension is at most 256.
The product sum plus a previous residue is bounded by 256*125**2+125,
below 2**22. Every partial sum and product is therefore exactly representable.
The division by 251 has quotient of size below 2**14 and rounding error
at most 2**-11. Its exact distance to any half-integer is at least 1/502,
so rounding to the nearest integer gives the correct centered remainder.
"""
import sys
import numpy as np

P = 251
WIDTH = 8192
BLOCK = 256


def reduce_mod(x, tmp):
    """In place centered remainder for integral float32 entries of size <= 4,000,125."""
    np.divide(x, np.float32(P), out=tmp)
    np.rint(tmp, out=tmp)
    np.multiply(tmp, np.float32(P), out=tmp)
    np.subtract(x, tmp, out=x)


def panel(x):
    """Left row operations taking <= BLOCK rows to reduced echelon form."""
    height, width = x.shape
    t = np.eye(height, dtype=np.float32)
    pivots = []
    for j in range(0, width, BLOCK):
        # Row operations from earlier column blocks are accumulated in t.
        y = x[:, j:j+BLOCK]
        if not np.any(y):
            continue
        if j:
            y = t @ y
            reduce_mod(y, np.empty_like(y))
        z = np.hstack((t, y))
        work = np.empty_like(z)
        for h in range(height, z.shape[1]):
            i = len(pivots)
            valid = np.flatnonzero(z[i:, h])
            if not valid.size:
                continue
            k = i + int(valid[0])
            if i != k:
                z[[i, k]] = z[[k, i]]
            z[i] *= pow(int(z[i, h]), -1, P)
            reduce_mod(z[i], work[i])
            factors = z[:, h:h+1].copy()
            factors[i] = 0
            np.multiply(factors, z[i], out=work)
            z -= work
            reduce_mod(z, work)
            pivots.append(j + h - height)
            if len(pivots) == height:
                return np.array(pivots), z[:, :height]
        t = z[:, :height].copy()
    return np.array(pivots, dtype=np.intp), t[:len(pivots)]


def eliminate(rows, start, pivots, basis):
    """Remove components along normalized basis rows in cache-sized chunks."""
    for i in range(0, len(rows), 512):
        dest = rows[i:i+512, start:]
        coeffs = np.ascontiguousarray(dest[:, pivots])
        product = coeffs @ basis
        np.subtract(dest, product, out=dest)
        reduce_mod(dest, product)


def rank(stream, width=WIDTH):
    blocks = []
    known = np.zeros(width, dtype=bool)
    size = 0
    while size < width:
        data = stream.read(max(BLOCK, width-size)*width)
        if not data:
            return size
        if len(data) % width:
            raise ValueError("Incomplete input row")
        rows = np.frombuffer(data, dtype=np.uint8).reshape(-1, width).astype(np.float32)
        del data
        for i in range(0, len(rows), 512):
            z = rows[i:i+512]
            reduce_mod(z, np.empty_like(z))
        for block in blocks:
            eliminate(rows, *block)
        for i in range(0, len(rows), BLOCK):
            start = int(np.argmin(known))
            x = rows[i:i+BLOCK, start:]
            pivots, trans = panel(x)
            if not len(pivots):
                continue
            basis = trans @ x
            reduce_mod(basis, np.empty_like(basis))
            if not np.array_equal(basis[:, pivots], np.eye(len(pivots))):
                raise ArithmeticError("Panel normalization failed")
            known[start+pivots] = True
            size += len(pivots)
            block = (start, pivots, basis)
            blocks.append(block)
            eliminate(rows[i+BLOCK:], *block)
            if size == width:
                break
    # Drain an upstream producer even when a prefix already proves full rank.
    while True:
        data = stream.read(1024*width)
        if not data:
            return size
        if len(data) % width:
            raise ValueError("Incomplete input row")


if __name__ == "__main__":
    result = rank(sys.stdin.buffer)
    print("rank", result)
    sys.exit(int(result != WIDTH))
