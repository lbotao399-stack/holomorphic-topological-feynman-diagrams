// Ordinary Taylor chains. Input m,b,d and up to three positive Y indices.
// Zero Y indices request the positive ideal alone. With a Y argument
// include the z line relative to its Euler field, at total Euler weight zero.
#ifdef NDEBUG
#error Assertions must be enabled
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int p = 1009;
int inv[p];
using Entry = pair<int, int>;
using Col = vector<Entry>;
struct Echelon {
  vector<Col> piv;
  vector<int> x;
  int count = 0;
  Echelon(int n) : piv(n), x(n) {}
  void add(const Col &col) {
    int j = -1;
    for (auto [i, v] : col) {
      j = max(j, i);
      x[i] += v;
    }
    for (; j >= 0; --j) {
      int f = x[j] % p;
      if (f < 0)
        f += p;
      x[j] = 0;
      if (!f)
        continue;
      if (piv[j].empty()) {
        ++count;
        piv[j].emplace_back(j, 1);
        for (int i = j - 1; i >= 0; --i) {
          int v = x[i] % p;
          x[i] = 0;
          if (v)
            piv[j].emplace_back(i, v * inv[f] % p);
        }
        return;
      }
      for (size_t i = 1; i < piv[j].size(); ++i) {
        auto [r, v] = piv[j][i];
        x[r] = (x[r] - f * v) % p;
      }
    }
  }
};
// The high bit records B. The other digits encode (index,z exponent).
// The three Y arguments are labelled. The last exponent is determined by d.
struct Word {
  array<int, 6> a = {};
  int y = 0, t = 0, w = 0;
  uint64_t key(int n) const {
    uint64_t key = 16 * y + t;
    for (int i = 0; i < n; ++i) {
      int r = a[i] % 512;
      assert(n < 6 || r < 256);
      key = key * (n < 6 ? 1024 : 512) + (a[i] / 512) * (n < 6 ? 512 : 256) + r;
    }
    return key;
  }
};
struct Words {
  int n, left, right, last;
  vector<Word> all;
  unordered_map<uint64_t, int> index;
  void make(Word w, int slot, int m, int b, int d) {
    int r = n - slot;
    if (m < 0 || b < 0 || b > r || d < 0 || (!left && m < r - b))
      return;
    if (!r) {
      if (m || b || (!left && d))
        return;
      for (int i = (right ? 0 : d); i <= d; ++i) {
        for (int j = (last ? 0 : d - i); j <= d - i; ++j) {
          w.y = i;
          w.t = j;
          w.w = d - i - j;
          index.emplace(w.key(n), int(all.size()));
          all.push_back(w);
        }
      }
      return;
    }
    // All E entries precede all B entries.
    int s = b == r;
    for (int i = r == 1 ? m : (left ? 0 : 1 - s); i <= m; ++i) {
      for (int u = r == 1 && !left ? d : 0; u <= d; ++u) {
        if (!s && i == 0 && (!left || u == 1))
          continue;
        int a = 512 * s + 16 * i + u;
        if (slot && a <= w.a[slot - 1])
          continue;
        w.a[slot] = a;
        make(w, slot + 1, m - i, b - s, d - u);
      }
    }
  }
  Words(int n, int m, int b, int d, int l, int r, int last)
      : n(n), left(l), right(r), last(last) {
    make(Word{}, 0, m, b, d);
    assert(index.size() == all.size());
  }
  Col boundary(const Word &w) const {
    Col col;
    for (int i = 0; i <= n; ++i) {
      int a = w.a[i];
      if (a >= 512)
        break;
      int e = a >> 4, u = a % 16;
      auto put = [&](Word z, int c, int parity) {
        if (c)
          col.emplace_back(index.at(z.key(n)), parity % 2 ? -c : c);
      };
      // Only E_0 acts on the Y factors, with density weight 1+w/2.
      if (!e && left) {
        Word z = w;
        for (int k = i; k < n; ++k)
          z.a[k] = w.a[k + 1];
        int c = 2 * w.y + (2 + left) * u;
        if (c) {
          z.y += u - 1;
          put(z, c, i + 1);
          z.y = w.y;
        }
        c = 2 * w.t + (2 + right) * u;
        if (right && c) {
          z.t += u - 1;
          put(z, c, i + 1);
          z.t = w.t;
        }
        c = 2 * w.w + (2 + last) * u;
        if (last && c) {
          z.w += u - 1;
          put(z, c, i + 1);
        }
      }
      for (int j = i + 1; j <= n; ++j) {
        int h = w.a[j], s = h >> 9, v = h % 16, f = (h >> 4) % 32;
        int c = 2 * (e + 1) * v - (2 * f + 2 - s) * u;
        if (!c)
          continue;
        int term = 512 * s + 16 * (e + f) + u + v - 1;
        if (term == 1)
          continue; // omit the z Euler field
        Word z = w;
        int l = 0;
        bool repeat = false;
        for (int k = 0; k <= n; ++k)
          if (k != i && k != j) {
            int x = w.a[k];
            if (x == term) {
              repeat = true;
              break;
            }
            if (x < term)
              ++l;
            z.a[k - (i < k) - (j < k) + (x > term)] = x;
          }
        if (repeat)
          continue;
        z.a[l] = term;
        put(z, c, i + j + l);
      }
    }
    return col;
  }
};
int check(int m, int b, int d, int l = 0, int r = 0, int s = 0) {
  assert(m >= 8 && m <= 26 && b >= 0 && b <= 4 && d >= 0 && d <= 8 - b);
  if (l) {
    assert(m <= 10 && d == 8 - b);
    int count = 1 + (r > 0) + (s > 0);
    assert(2 * (d + count - m - 5) + b + l + r + s == 0);
  }
  int n = l ? 5 : 4;
  Words src(n - 1, m, b, d - 1, l, r, s), mid(n, m, b, d, l, r, s),
      end(n + 1, m, b, d + 1, l, r, s);
  Echelon up(src.all.size()), dn(mid.all.size());
  vector<Col> u;
  for (auto w : mid.all) {
    u.push_back(src.boundary(w));
    up.add(u.back());
  }
  vector<int> z(src.all.size());
  // The composition is checked integrally even past rank saturation.
  for (auto w : end.all) {
    auto v = mid.boundary(w);
    for (auto [j, c] : v)
      for (auto [i, f] : u[j])
        z[i] += c * f;
    for (auto [j, c] : v)
      for (auto [i, f] : u[j])
        assert(z[i] == 0);
    if (up.count + dn.count < int(mid.all.size()))
      dn.add(v);
  }
  int defect = int(mid.all.size()) - up.count - dn.count;
  cout << m << " " << b << " " << d << " " << l << " " << r << " " << s << " "
       << mid.all.size() << " " << up.count << " " << dn.count << " " << defect
       << endl;
  return defect;
}
int main() {
  inv[1] = 1;
  for (int i = 2; i < p; ++i)
    inv[i] = p - (p / i) * inv[p % i] % p;
  int m, b, d, l, r, s;
  while (cin >> m >> b >> d >> l >> r >> s)
    check(m, b, d, l, r, s);
}
