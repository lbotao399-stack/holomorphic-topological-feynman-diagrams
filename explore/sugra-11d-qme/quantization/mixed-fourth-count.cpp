// Positive ideal. Each exterior letter encodes 1024*species + 32*index
// + z degree. All sums of indices are at most 27 and all z sums at most
// 18, so bracket addition never carries to the next digit.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
constexpr int p = 251;
int inv[p];
using Word = array<int, 6>;
using Entry = pair<int, int>;
using Col = vector<Entry>;
uint64_t key(Word w, int n) {
  assert(n <= 5); // Keys index the middle and lower rows only.
  uint64_t h = 0;
  for (int i = 0; i < n; i++)
    h = (h << 11) | w[i];
  return h;
}
// Sparse elimination over F_251. A nonzero packed entry stores index and
// residue. The two bitsets visit just the potentially nonzero rows.
struct Rank {
  vector<vector<unsigned>> piv;
  vector<long long> val;
  vector<uint64_t> bits, high;

  int top = -1, count = 0;
  vector<vector<unsigned>> factors;
  vector<int> order;
  vector<unsigned> trace;
  bool track = false;
  Rank(int n) : piv(n), val(n), bits((n + 63) / 64), high((n + 4095) / 4096) {}
  inline void put(int i, int v) {
    int j = i >> 6;
    high[j >> 6] |= 1ULL << (j & 63);
    bits[j] |= 1ULL << (i & 63);
    top = max(top, j >> 6);
    val[i] += v;
  }
  int pop() {
    while (top >= 0 && high[top] == 0)
      --top;
    if (top < 0)
      return -1;
    int j = (top << 6) + 63 - countl_zero(high[top]);
    int x = 63 - countl_zero(bits[j]);
    bits[j] ^= 1ULL << x;
    if (!bits[j])
      high[top] ^= 1ULL << (j & 63);
    return (j << 6) + x;
  }
  void add(const Col &v) {
    trace.clear();
    for (auto [i, c] : v)
      put(i, c);
    while (true) {
      int j = pop();
      if (j < 0)
        return;
      int h = val[j] % p;
      val[j] = 0;
      if (!h)
        continue;
      if (h < 0)
        h += p;
      if (piv[j].empty()) {
        auto &x = piv[j];
        ++count;
        if (track) {
          order.push_back(j);
          trace.push_back(inv[h]);
          factors.push_back(trace);
        }
        while (true) {
          int i = pop();
          if (i < 0)
            break;
          int g = val[i] % p;
          val[i] = 0;
          if (g) {
            if (g < 0)
              g += p;
            x.push_back((i << 8) | (g * inv[h] % p));
          }
        }
        if (x.empty())
          x.push_back(0);
        return;
      }
      if (track)
        trace.push_back((j << 8) | h);

      for (unsigned x : piv[j])
        if (x)
          put(x >> 8, -h * int(x & 255));
    }
  }
};
struct Setup {
  int n, m, b, d, maxa, cost;
  // cost 0 keeps the words with at most maxa quotient slots. Cost 1
  // additionally admits a single E argument of z degree two. Cost 2
  // takes the quotient of the latter chain complex by the former.
  bool valid(Word w, int len) {
    int a = b;
    bool mark = false;
    for (int i = 0; i < len - b; ++i) {
      int t = w[i] % 32;
      a += t >= 2;
      mark |= t == 2;
    }
    return a <= maxa ? cost != 2 : (cost && a == maxa + 1 && mark);
  }
  template <class F>
  void rec(Word &w, int pos, int len, int index, int deg, F &f) {
    int r = len - pos;
    int s = (r <= b);
    if (index < max(0, r - b) || deg < 0)
      return;
    if (!r) {
      if (!index && !deg && valid(w, len))
        f(w);
      return;
    }
    int prev = pos ? w[pos - 1] + 1 : 0;
    for (int i = r == 1 ? index : 1 - s; i <= index; ++i) {
      for (int t = r == 1 ? deg : 0; t <= deg; ++t) {
        int a = 1024 * s + 32 * i + t;
        if (a < prev)
          continue;
        w[pos] = a;
        rec(w, pos + 1, len, index - i, deg - t, f);
      }
    }
  }
  template <class F> void words(int len, F f) {
    if (b > len)
      return;
    Word w = {};
    rec(w, 0, len, m, d + len - n, f);
  }
};
struct Basis {
  int n;
  bool quotient;
  unordered_map<uint64_t, int> idx;
  vector<Word> arr;
  Basis(Setup &s, int len) : n(len), quotient(s.cost == 2) {
    s.words(len, [&](const Word &w) {
      idx.emplace(key(w, n), arr.size());
      arr.push_back(w);
    });
    assert(arr.size() == idx.size());
    auto degree = [&](const Word &w) {
      return count_if(w.begin(), w.begin() + n,
                      [](int v) { return v % 32 >= 2; });
    };
    stable_sort(arr.begin(), arr.end(), [&](const Word &x, const Word &y) {
      return degree(x) < degree(y);
    });
    for (int i = 0; i < arr.size(); i++)
      idx.at(key(arr[i], n)) = i;
  }
  void boundary(const Word &w, Col &y) {
    y.clear();
    for (int i = 0; i <= n; i++) {
      int a = w[i];
      if (a >= 1024)
        break;
      for (int j = i + 1; j <= n; j++) {
        int b = w[j];
        int v = 2 * ((a >> 5) + 1) * (b % 32) -
                (2 * ((b >> 5) % 32) + 2 - (b >> 10)) * (a % 32);
        if (!v)
          continue;
        int t = a + b - 1; // add indices and subtract one z derivative
        Word z = {};
        int r = 0;
        for (int k = 0; k <= n; ++k)
          if (k != i && k != j) {
            if (w[k] == t) {
              r = -1;
              break;
            }
            if (w[k] < t)
              ++r;
            z[k - (k > i) - (k > j) + (w[k] > t)] = w[k];
          }
        if (r == -1)
          continue;
        z[r] = t;
        auto it = idx.find(key(z, n));
        if (it == idx.end()) {
          assert(quotient);
          continue;
        }
        y.emplace_back(it->second, (i + j + r) % 2 ? -v : v);
      }
    }
  }
};

// When few pivots are missing, compute the remaining quotient once.
// Each basis coordinate maps to its nonpivot coordinates there.
struct Remaining {
  int k;
  Rank rank;
  vector<int> image;
  Remaining(const Rank &b, const vector<char> &deleted, int k)
      : k(k), rank(k), image(k * deleted.size()) {
    int id = 0;
    for (int j = 0; j < int(deleted.size()); j++) {
      if (deleted[j])
        continue;
      int *dst = &image[j * k];
      if (b.piv[j].empty()) {
        assert(id < k);
        dst[id++] = 1;
        continue;
      }
      int batch = 0;
      for (unsigned x : b.piv[j])
        if (x) {
          const int *src = &image[int(x >> 8) * k];
          int factor = p - int(x & 255);
          for (int i = 0; i < k; ++i)
            dst[i] += src[i] * factor;
          if (++batch == 30000) {
            for (int i = 0; i < k; ++i)
              dst[i] %= p;
            batch = 0;
          }
        }
      for (int i = 0; i < k; ++i)
        dst[i] %= p;
    }
    assert(id == k);
  }
  void add(const Col &v) {
    vector<int> col(k);
    for (auto [j, c] : v)
      for (int i = 0; i < k; i++)
        col[i] += c * image[j * k + i];
    Col w;
    for (int i = 0; i < k; i++)
      if (col[i] % p)
        w.emplace_back(i, col[i] % p);
    rank.add(w);
  }
};
void run(Setup s, int lower) {
  Basis lo(s, s.n - 1), mid(s, s.n), low2(s, s.n - 2);
  int nb = mid.arr.size();
  assert(nb < (1 << 22));
  Rank a(lo.arr.size()), b(nb), prev(low2.arr.size());
  Col y;
  vector<char> deleted(nb);
  for (auto w : lo.arr) {
    low2.boundary(w, y);
    prev.add(y);
  }
  int rmax = lo.arr.size() - prev.count;
  for (int j = 0; j < nb && a.count < rmax; j++) {
    int old = a.count;
    lo.boundary(mid.arr[j], y);
    a.add(y);
    deleted[j] = (a.count > old);
  }
  // Project away the selected independent columns of the previous
  // boundary. Projection is injective on cycles by zero composition.
  vector<Col> box[16];
  s.words(s.n + 1, [&](const Word &w) {
    mid.boundary(w, y);
    erase_if(y, [&](auto e) { return deleted[e.first]; });
    if (!y.empty())
      box[y.size()].push_back(y);
  });
  int target = nb - a.count - lower;
  unique_ptr<Remaining> small;
  for (auto &stack : box) {
    for (auto &v : stack) {
      if (b.count + (small ? small->rank.count : 0) >= target)
        break;
      if (!small && nb - a.count - b.count <= 96)
        small = make_unique<Remaining>(b, deleted, nb - a.count - b.count);
      if (small)
        small->add(v);
      else
        b.add(v);
    }
  }
  int r = b.count + (small ? small->rank.count : 0);
  cout << s.n << ' ' << s.m << ' ' << s.b << ' ' << s.d << ' ' << s.maxa << ' '
       << s.cost << ' ' << nb << ' ' << a.count << ' ' << r << ' '
       << nb - a.count - r << endl;
}

// Produce candidate cocycles on the extra quadratic quotient. Integer
// checks in the Python driver certify every reconstructed vector.
void solve(Setup s, int ndigits, const string &dir) {
  Basis lo(s, s.n - 1), mid(s, s.n);
  int nb = mid.arr.size();
  Rank a(lo.arr.size()), b(nb);
  b.track = true;
  Col y;
  vector<char> deleted(nb);
  for (int j = 0; j < nb; ++j) {
    int old = a.count;
    lo.boundary(mid.arr[j], y);
    a.add(y);
    deleted[j] = (a.count > old);
  }
  vector<int> select;
  vector<Col> rows;
  s.words(s.n + 1, [&](const Word &w) {
    mid.boundary(w, y);
    erase_if(y, [&](auto e) { return deleted[e.first]; });
    if (y.empty())
      return;
    int old = b.count;
    if (a.count + b.count < nb)
      b.add(y);
    if (b.count > old)
      select.push_back(rows.size());
    rows.push_back(y);
  });
  vector<int> free;
  for (int i = 0; i < nb; i++)
    if (!deleted[i] && b.piv[i].empty())
      free.push_back(i);

  if (free.size() > 10)
    exit(12);
  ofstream test(dir + ".mat");
  test << nb << " " << a.count << " " << b.count << " " << rows.size() << endl;
  for (int i = 0; i < nb; ++i)
    if (deleted[i])
      test << i << " ";
  test << "\n";
  for (auto &v : rows) {
    for (auto [i, c] : v)
      test << i << " " << c << " ";
    test << '\n';
  }
  ofstream digits(dir + ".dig");
  digits << free.size() << " " << ndigits << " " << p << endl;
  for (int u : free) {
    vector<int> rhs(rows.size());
    vector<int> vec(nb), z(nb);

    digits << u << endl;
    for (int digit = 0; digit < ndigits; ++digit) {
      for (int k = 0; k < b.count; k++) {
        int j = b.order[k];
        auto &f = b.factors[k];
        long long val = rhs[select[k]];
        for (int q = 0; q + 1 < f.size(); q++)
          val -= int(f[q] & 255) * z[f[q] >> 8];
        z[j] = val * int(f.back()) % p;
      }
      vec[u] = digit == 0;
      for (int i = 0; i < nb; i++) {
        if (b.piv[i].empty())
          continue;
        long long val = z[i];
        for (auto c : b.piv[i])
          if (c)
            val -= int(c & 255) * vec[c >> 8];
        int v = val % p;
        if (v < 0)
          v += p;
        vec[i] = v;
      }
      for (int k = 0; k < rows.size(); k++) {
        for (auto [i, c] : rows[k])
          rhs[k] -= c * vec[i];
        if (rhs[k] % p) {
          cerr << "failed " << digit << " " << k << endl;
          exit(19);
        }
        rhs[k] /= p;
      }
      for (int v : vec)
        digits << v << " ";
      digits << "\n";
    }
  }
}

int main(int argc, char **argv) {
  inv[1] = 1;
  for (int i = 2; i < p; ++i)
    inv[i] = p - p / i * inv[p % i] % p;
  Setup s;
  int lower;
  while (cin >> s.n >> s.m >> s.b >> s.d >> s.maxa >> s.cost >> lower) {
    assert((s.n == 4 || s.n == 5) && s.m <= 27 && s.d <= 17 && s.b <= s.maxa);
    if (s.cost == 2) {
      assert(argc == 2);
      solve(s, 40, argv[1]);
    } else
      run(s, lower);
  }
}
