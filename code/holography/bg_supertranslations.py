"""Two even and three odd translations on the Ber-twisted relative meson complex."""

from functools import cache

from .bg_complex_k import M, MM, P, T


class Supertranslations:
    """Act on BGk chains, with the ordered keys returned by bg_words.n4_letters."""

    def __init__(self, bg, keys):
        self.bg = bg
        self.keys = tuple(keys)
        self.index = {key: i for i, key in enumerate(self.keys)}
        self.word = cache(self._word)

    @staticmethod
    def parity(direction):
        if direction in (1, 2, 3):
            return 1
        if direction in ("z1", "z2"):
            return 0
        raise ValueError(
            "use theta directions 1, 2, 3 or holomorphic directions z1, z2"
        )

    def _shift(self, key, direction, odd):
        m, n, indices = key
        if odd:
            if direction in indices:
                return None, 0
            target = (m, n, tuple(sorted((*indices, direction))))
            weight = (-1) ** sum(i > direction for i in indices)
        elif direction == "z1":
            target, weight = (m + 1, n, indices), m + 1
        else:
            target, weight = (m, n + 1, indices), n + 1
        if target not in self.index:
            raise ValueError(
                f"the translation needs letter {target} above the supplied cutoff"
            )
        return self.index[target], weight

    def _word(self, word, direction):
        odd = self.parity(direction)
        out, prefix = {}, 0
        for pos, letter in enumerate(word):
            target, weight = self._shift(self.keys[letter], direction, odd)
            if weight:
                key = word[:pos] + (target,) + word[pos + 1 :]
                out[key] = out.get(key, 0) + (-1) ** (odd * prefix) * weight
            prefix += self.bg.alg.par[letter]
        return tuple((key, c) for key, c in out.items() if c)

    def apply(self, poly, direction, *, endpoints=True):
        """Translate a sparse chain. endpoints=False applies only the word derivation."""
        odd = self.parity(direction)
        out = {}
        if endpoints:
            connection, _ = self._shift((0, 0, ()), direction, odd)
        for mono, weight in poly.items():
            prefix = 0
            for pos, (kind, word, left, right) in enumerate(mono):
                for moved, coefficient in self.word(word, direction):
                    sign = (-1) ** (odd * (prefix + int(kind in (M, P))))
                    if kind == T:
                        cyclic_sign, moved = self.bg.alg.canon_cyclic(moved)
                        sign *= cyclic_sign
                    if sign:
                        factors = (
                            mono[:pos] + ((kind, moved, left, right),) + mono[pos + 1 :]
                        )
                        perm, key = self.bg.canon(factors)
                        if perm:
                            out[key] = (
                                out.get(key, 0) + perm * sign * coefficient * weight
                            )
                prefix += self.bg.par(mono[pos])
            if endpoints:
                for flavour in range(self.bg.k):
                    for kind, sign in ((MM, 1), (P, (-1) ** odd)):
                        factors = ((kind, (connection,), flavour, flavour),) + mono
                        perm, key = self.bg.canon(factors)
                        if perm:
                            out[key] = out.get(key, 0) + perm * sign * weight
        return {key: c for key, c in out.items() if c}
