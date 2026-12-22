// Sparse row elimination. Each row arrives in strictly increasing column order.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using Row = std::vector<std::pair<int, int>>;

int main(int argc, char **argv) {
    assert(argc == 3);
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    const int p = std::stoi(argv[1]);
    const int n = std::stoi(argv[2]);
    assert((p == 997 || p == 1009) && n > 0);
    std::vector<int> inv(p);
    inv[1] = 1;
    for (int i = 2; i < p; ++i)
        inv[i] = p - (p / i) * inv[p % i] % p;
    std::vector<Row> piv(n), rows;
    int width;
    while (std::cin >> width) {
        Row row;
        int prev = -1;
        for (int j = 0; j < width; ++j) {
            int i, t;
            std::cin >> i >> t;
            assert(std::cin && i >= 0 && i < n && i > prev);
            prev = i;
            t = (t % p + p) % p;
            if (t) row.emplace_back(i, t);
        }
        if (!row.empty()) rows.push_back(std::move(row));
    }
    assert(std::cin.eof());
    std::stable_sort(rows.begin(), rows.end(), [](const Row &x, const Row &y) {
        return x.size() < y.size();
    });
    std::vector<int> a(n);
    int rank = 0;
    for (const auto &row : rows) {
        int left = row.front().first, right = row.back().first;
        for (auto [i, k] : row) a[i] = k;
        int count = 0;
        for (int i = left; i <= right; ++i) {
            int z = a[i] % p;
            if (!z) continue;
            if (piv[i].empty()) {
                for (int j = i; j <= right; ++j)
                    if (a[j] % p)
                        piv[i].emplace_back(j, inv[z] * (a[j] % p) % p);
                ++rank;
                break;
            }
            // Each update adds at most (p-1)^2 to any single entry.
            if (++count % 500 == 0)
                for (int j = i; j <= right; ++j) a[j] %= p;
            for (auto [j, k] : piv[i]) a[j] += (p - z) * k;
            right = std::max(right, piv[i].back().first);
        }
        std::fill(a.begin() + left, a.begin() + right + 1, 0);
    }
    std::cout << rank << '\n';
}
