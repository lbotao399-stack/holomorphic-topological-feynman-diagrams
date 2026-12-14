// Degree lower sets and two-pass interpolation of marked moments.
#define main tensor_grid_main
#include "cube_sign.cpp"
#undef main
#include <array>

constexpr int N = 48828125; // 5^11
constexpr UI absent = ~UI(0);
struct Grid {
  int limit[2048];
  vector<pair<int, int>> tests[11];
  explicit Grid(const string &rules) {
    fill(limit, limit + 2048, 44);
    ifstream f(rules);
    assert(f.good());
    int i, s;
    while (f >> i >> s) {
      assert(0 < i && i < 2048 && 0 <= s && s <= 44);
      limit[i] = s;
      tests[__builtin_ctz(i)].emplace_back(i, s);
    }
    assert(f.eof() && limit[2047] <= 22);
  }
  template <class F> void visit(int high, F &&sample) const {
    int a[11] = {};
    int j = high;
    for (int k = 7; k < 11; k++) {
      a[k] = j % 5;
      j /= 5;
    }
    auto push = [&](auto &&self, int k, int idx) -> void {
      int bound = 4;
      for (auto [mask, b] : tests[k]) {
        mask ^= 1 << k;
        for (; mask; mask &= mask - 1)
          b -= a[__builtin_ctz(mask)];
        bound = min(bound, b);
      }
      for (int q = (k >= 7 ? a[k] : 0); q <= min(bound, k >= 7 ? a[k] : 4);
           q++) {
        a[k] = q;
        if (k)
          self(self, k - 1, idx * 5 + q);
        else
          sample(idx * 5 + q, a);
      }
    };
    push(push, 10, 0);
  }
};
UI residue(long n) { return n >= 0 ? UI(n) : P - UI(-n); }
void newton(vector<UI> &v) {
  // W[0] gives forward divided differences. W[1] expands each
  // falling factorial in the monomial basis.
  UI W[2][5][5]{};
  int fact[5] = {1, 1, 2, 6, 24}, row[6] = {1};
  for (int i = 0; i < 5; i++) {
    for (int j = 0; j <= i; j++) {
      UI d = invert(fact[j] * fact[i - j]);
      W[0][i][j] = encode((i - j) % 2 ? P - d : d);
      W[1][j][i] = encode(residue(row[j]));
    }
    for (int j = i + 1; j >= 0; j--)
      row[j] = (j ? row[j - 1] : 0) - (i + 1) * row[j];
  }
  for (int step = 0; step < 2; step++)
    for (int stride = 1; stride < N; stride *= 5) {
      for (int start = 0; start < N; start += 5 * stride)
        for (int z = start; z < start + stride; z++) {
          if (v[z] == absent)
            continue;
          UI a[5], b[5]{};
          int k = 0;
          while (k < 5 && v[z + k * stride] != absent) {
            a[k] = v[z + k * stride];
            k++;
          }
          for (int i = 0; i < k; i++)
            for (int j = 0; j <= i; j++) {
              int u = step ? j : i, r = step ? i : j;
              b[u] += mont(a[r], W[step][u][r], P, invP);
            }
          for (int i = 0; i < k; i++)
            v[z + i * stride] = b[i] % P;
        }
    }
}
int main(int argc, char **argv) {
  assert(argc == 4);
  Net net;
  net.init(stoi(argv[1]));
  Grid grid(argv[2]);
  UI coords[5];
  for (int i = 0; i < 5; i++)
    coords[i] = encode(i + 1);
  vector<UI> v(N, absent);
  int total = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : total)
  for (int h = 0; h < 625; h++) {
    UI Z[11][lanes]{};
    int used = 0, where[lanes];
    auto flush = [&]() {
      V T[12];
      for (int j = 0; j < 11; j++)
        T[j] = load(Z[j]);
      T[11] = net.one;
      UI out[lanes];
      save(out, net.eval(T));
      for (int i = 0; i < used; i++)
        v[where[i]] = out[i];
      used = 0;
    };
    grid.visit(h, [&](int idx, const int *digits) {
      for (int j = 0; j < 11; j++)
        Z[j][used] = coords[digits[j]];
      where[used++] = idx;
      total++;
      if (used == lanes)
        flush();
    });
    if (used) {
      for (auto &a : Z)
        fill(a + used, a + lanes, a[0]);
      flush();
    }
  }
  newton(v);
  for (auto &x : v)
    if (x == absent)
      x = 0;
  cerr << "grid " << total << endl;
  UI nz = 0, np = 0;
  int64_t lo = 0, hi = 0;
  ofstream out(argv[3], ios::binary);
  static_assert(sizeof(int) == 4);
  int endian = 1;
  assert(*reinterpret_cast<char *>(&endian));
  for (int i = 0; i < N; i++) {
    UI x = decode(v[i]);
    int64_t y = x > P / 2 ? int64_t(x) - int64_t(P) : int64_t(x);
    if (!y)
      continue;
    ++nz;
    np += y > 0;
    lo = min(lo, y);
    hi = max(hi, y);
    out.write((const char *)&i, 4);
    out.write((const char *)&y, 8);
  }
  out.close();
  assert(out.good());
  cout << P << " " << nz << " " << np << " " << lo << " " << hi << " " << endl;
  return 0;
}
