#pragma once
#include "../../mixed-panel.hpp"
#include <numeric>
#include <iostream>
#include <stdexcept>
inline void borderCheck(bool good) {
  if (!good)
    throw std::runtime_error("invalid residual minor or solve");
}
// Dense residual minors over F_251. The lower part records row additions,
// the diagonal the reciprocal pivots, and the upper part unit-row tails.
struct Border {
  using Byte = uint8_t;
  using V = std::vector<int>;
  using Tiny = std::vector<uint8_t>;
  V pos, order;
  Tiny lu;
  int k = 0;
  void reduce(Tiny &x, int m, int n, V const &rows, std::vector<Byte> &used,
              bool keep = true) {
    using namespace std;
    const int p = 251, w = 192;
    borderCheck(int64_t(x.size()) == int64_t(m) * n && n == int(rows.size()));
    borderCheck(m >= 0 && n >= 0 && m <= 30000 && n <= 30000 && k == 0);
    for (int id : rows)
      borderCheck(id >= 0 && id < int(used.size()));
    for (auto c : x)
      borderCheck(c < p);
    V rid(m), cols;
    iota(rid.begin(), rid.end(), 0);
    vector<double> invs(w), lift(w * w), tail(w * n), fac(m * w), work(w * n);
    vector<int> band(m * w);
    auto ptr = [&](int i) { return x.data() + int64_t(i) * n; };
    auto strip = [&](int i) { return band.data() + i * w; };
    auto inverse = [](int a) {
      int b = 1;
      for (int t = 249; t; t >>= 1, a = a * a % 251)
        if (t & 1)
          b = b * a % 251;
      return b;
    };
    int r = 0;
    for (int first = 0; first < n && r < m; first += w) {
      int last = min(first + w, n), base = r;
      for (int i = r; i < m; i++)
        copy(ptr(i) + first, ptr(i) + last, strip(i));
      for (int col = 0; col < last - first && r < m; col++) {
        if (used[rows[first + col]])
          continue;
        int pivot = r;
        while (pivot < m && !(strip(pivot)[col] % p))
          pivot++;
        if (pivot == m)
          continue;
        if (r != pivot) {
          swap(rid[r], rid[pivot]);
          swap_ranges(ptr(r), ptr(r) + n, ptr(pivot));
          swap_ranges(strip(r) + col, strip(r) + last - first, strip(pivot) + col);
          swap_ranges(fac.data() + r * w, fac.data() + r * w + (r - base),
                      fac.data() + pivot * w);
        }
        int d = r - base, a = inverse(strip(r)[col] % p);
        invs[d] = a;
        for (int j = col; j < last - first; j++) {
          strip(r)[j] = strip(r)[j] % p * a % p;
          ptr(r)[first + j] = strip(r)[j];
        }
        ptr(r)[first + col] = a;
        for (int i = r + 1; i < m; i++) {
          int b = (p - strip(i)[col] % p) % p;
          ptr(i)[first + col] = b;
          fac[i * w + d] = b;
          if (b)
            for (int j = col + 1; j < last - first; j++)
              strip(i)[j] += b * strip(r)[j];
        }
        cols.push_back(first + col);
        r++;
      }
      int width = r - base;
      if (!width || last == n || r == m)
        continue;
      fill(lift.begin(), lift.end(), 0.);
      for (int i = 0; i < width; i++) {
        lift[i * w + i] = 1;
        for (int j = 0; j < i; j++)
          for (int z = 0; z <= j; z++)
            lift[i * w + z] += fac[(i + base) * w + j] * lift[j * w + z];
        for (int z = 0; z <= i; z++)
          lift[i * w + z] = int(lift[i * w + z]) % p * int(invs[i]) % p;
      }
      int d = n - last;
      for (int i = 0; i < width; i++)
        copy(ptr(i + base) + last, ptr(i + base) + n, work.data() + i * d);
      mixed_panel::product(width, d, width, lift.data(), w, work.data(), tail.data());
      for (int i = 0; i < width; i++)
        for (int j = 0; j < d; j++)
          ptr(i + base)[last + j] = tail[i * d + j] = int(tail[i * d + j]) % p;
      for (int i = r; i < m; i += w) {
        int nb = min(w, m - i);
        mixed_panel::product(nb, d, width, fac.data() + i * w, w, tail.data(), work.data());
        for (int u = 0; u < nb; u++)
          for (int j = 0; j < d; j++)
            ptr(i + u)[last + j] = (int(work[u * d + j]) + ptr(i + u)[last + j]) % p;
      }
    }
    k = r;
    order.assign(m, -1);
    for (int i = 0; i < k; i++) {
      pos.push_back(rows[cols[i]]);
      borderCheck(!used[pos.back()]);
      used[pos.back()] = 1;
      order[rid[i]] = i;
    }
    if (!keep)
      return;
    lu.resize(int64_t(k) * k);
    for (int i = 0; i < k; i++)
      for (int j = 0; j < k; j++)
        lu[int64_t(i) * k + j] = ptr(i)[cols[j]];
  }
  // The pivot multipliers live on the permuted rows. The panel pivot
  // entries hold inverses. First apply additions and diagonal rescalings,
  // then solve the unit upper system. All products have at most 144 terms.
  // x receives the solution of the selected minor times x = b.
  void solve(std::vector<uint32_t> &x, int n) const {
    using namespace std;
    borderCheck(int64_t(x.size()) == int64_t(k) * n);
    for (auto v : x)
      borderCheck(v < 251);
    const int p = 251, w = 144;
    vector<double> a(w * w), b(w * n), c(w * n);
    auto get = [&](int i, int j) { return lu[int64_t(i) * k + j]; };
    auto line = [&](int i) { return x.data() + int64_t(i) * n; };
    for (int phase = 0; phase < 2; phase++) {
      auto id = [&](int i) { return phase ? k - 1 - i : i; };
      for (int i = 0; i < k; i += w) {
        int h = min(w, k - i);
        for (int j = 0; j < i; j += w) {
          for (int t = 0; t < h; t++)
            for (int l = 0; l < w; l++) {
              int z = get(id(i + t), id(j + l));
              a[t * w + l] = phase ? (p - z) % p : z;
            }
          for (int t = 0; t < w; t++)
            copy(line(id(j + t)), line(id(j + t)) + n, b.data() + t * n);
          mixed_panel::product(h, n, w, a.data(), w, b.data(), c.data());
          for (int t = 0; t < h; t++)
            for (int l = 0; l < n; l++)
              line(id(i + t))[l] = (line(id(i + t))[l] + int(c[t * n + l])) % p;
        }
        for (int t = 0; t < h; t++) {
          int r = id(i + t);
          auto cur = line(r);
          for (int j = 0; j < t; j++) {
            int q = id(i + j), v = get(r, q);
            if (!v)
              continue;
            int z = phase ? p - v : v;
            for (int l = 0; l < n; l++)
              cur[l] += z * line(q)[l];
          }
          int z = phase ? 1 : get(r, r);
          for (int l = 0; l < n; l++)
            cur[l] = cur[l] % p * z % p;
        }
      }
    }
  }
};
inline std::vector<int> outerPivots(std::vector<uint8_t> &a, int m, int n) {
  std::vector<int> rows(n);
  std::iota(rows.begin(), rows.end(), 0);
  std::vector<uint8_t> used(n);
  Border b;
  b.reduce(a, m, n, rows, used, false);
  return b.pos;
}
