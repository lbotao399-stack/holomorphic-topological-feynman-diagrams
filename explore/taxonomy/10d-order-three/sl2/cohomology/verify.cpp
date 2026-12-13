// Independent replay by unrestricted slot permutations on the original momenta.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>

namespace {
using Integer = std::int64_t;
constexpr int max_slots = 11;
constexpr int max_size = 13;
int colors[max_slots];
int waves[max_size][max_slots][5];
int columns[max_size][3][5];
Integer minors[max_size][1 << max_slots];
Integer matrix[max_size][max_size];

Integer determinant(const int *slots, int row, int i = 0, int mask = 31) {
    if (i == 5) return 1;
    Integer value = 0;
    int sign = 1;
    for (int j = 0; j < 5; ++j) {
        if (!(mask & (1 << j))) continue;
        value += sign * waves[row][slots[i]][j]
                 * determinant(slots, row, i + 1, mask ^ (1 << j));
        sign = -sign;
    }
    return value;
}

Integer tabulate(int n, int size) {
    Integer maximum = 0;
    for (int row = 0; row < size; ++row) {
        std::fill_n(matrix[row], size, 0);
        for (int mask = 0; mask < (1 << (n + 1)); ++mask) {
            if (__builtin_popcount(mask) != 5) continue;
            int slots[5], a = 0;
            for (int k = 0; k <= n; ++k)
                if (mask & (1 << k)) slots[a++] = k;
            Integer det = determinant(slots, row);
            minors[row][mask] = det;
            maximum = std::max(maximum, det < 0 ? -det : det);
        }
    }
    return maximum;
}

int cyclic(int a, int b) {
    return b == (a + 1) % 3 ? 1 : -1;
}

// The bracket is retained at i. Its momentum has a second term at j.
// Use the two original minors with the sign of the reordering.
void multiply_minor(Integer *values, int size, const int *p,
                    const int *indices, int i, int j) {
    int sign = 1, mask = 0;
    for (int a = 0; a < 5; ++a) {
        int b = p[indices[a]];
        if (__builtin_parity(mask >> b)) sign = -sign;
        mask |= 1 << b;
    }
    if (mask & (1 << i)) {
        int between = (mask & ((1 << j) - 1)) >> (i + 1);
        int other_sign = __builtin_parity(between) ? -sign : sign;
        int other_mask = mask ^ (1 << i) ^ (1 << j);
        for (int row = 0; row < size; ++row)
            values[row] *= sign * minors[row][mask] + other_sign * minors[row][other_mask];
    } else {
        for (int row = 0; row < size; ++row)
            values[row] *= sign * minors[row][mask];
    }
}

int bracket(int n, int size, int i, int j) {
    if (colors[i] == colors[j]) return 0;
    int p[max_slots], merged[max_slots], a = 0, count = 0;
    for (int k = 0; k <= n; ++k)
        if (k != j) p[a++] = k;
    std::copy_n(colors, n + 1, merged);
    merged[i] = 3 - colors[i] - colors[j];
    const int bracket_sign = (j % 2 ? -1 : 1) * cyclic(colors[i], colors[j]);
    const int paired = n - 3 * (n % 2);
    do {
        int k = 0;
        while (k < paired && merged[p[k]] == merged[p[k + 1]]) k += 2;
        if (k != paired) continue;
        int sign = bracket_sign;
        if (n % 2) {
            int x = merged[p[k]], y = merged[p[k + 1]], z = merged[p[k + 2]];
            if (x == y || y == z || z == x) continue;
            sign *= cyclic(x, y);
        }
        ++count;
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < u; ++v)
                if (p[v] > p[u]) sign = -sign;
        for (int col = 0; col < size; ++col) {
            Integer values[max_size];
            std::fill_n(values, size, sign);
            for (int d = 0; d < 3; ++d)
                multiply_minor(values, size, p, columns[col][d], i, j);
            for (int row = 0; row < size; ++row) matrix[row][col] += values[row];
        }
    } while (std::next_permutation(p, p + n));
    return count;
}
} // namespace

int main() {
    int n, size;
    while (std::cin >> n >> size) {
        assert((n == 9 || n == 10) && size > 0 && size <= max_size);
        for (int i = 0; i <= n; ++i) {
            std::cin >> colors[i];
            assert(0 <= colors[i] && colors[i] < 3);
        }
        for (int k = 0; k < size; ++k)
            for (auto &list : columns[k]) {
                int mask = 0;
                for (auto &v : list) {
                    std::cin >> v;
                    assert(v >= 0 && v < n && !(mask & (1 << v)));
                    mask |= 1 << v;
                }
            }
        for (int row = 0; row < size; ++row)
            for (int i = 0; i <= n; ++i)
                for (auto &x : waves[row][i]) {
                    std::cin >> x;
                    assert(-16 <= x && x <= 16);
                }
        assert(std::cin);
        Integer maximum = tabulate(n, size);
        // Even if all permutations and brackets survive, the sum fits in int64.
        Integer permutations = 1;
        for (int i = 2; i <= n; ++i) permutations *= i;
        assert(maximum <= 100);
        assert(8 * maximum * maximum * maximum * permutations * (n + 1) * n / 2 < (Integer{1} << 62));
        int count = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j <= n; ++j) count += bracket(n, size, i, j);
        std::cout << count << ' ' << maximum;
        for (int row = 0; row < size; ++row)
            for (int col = 0; col < size; ++col) std::cout << ' ' << matrix[row][col];
        std::cout << '\n';
    }
}
