// Sequential Hölder certificate for projective graph integrals.
// Proposed weights and edge orders are checked by integer arithmetic.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using U = uint64_t;
using S = int64_t;
using W = __uint128_t;
using Z = __int128_t;
constexpr int D = 12, E = 11, K = 48;
constexpr U scale = U(1) << K, total = 15 * scale;
constexpr S N = 1 << 16;
S Stirling, low[N], high[N];
U powers[N];

// Directed base-two logarithm bounds, in units of 1/N.
S binary(U x, const S *table) {
  assert(x > 0);
  int k = 63 - __builtin_clzll(x);
  int i = (k >= 16 ? x >> (k - 16) : x << (16 - k)) - N;
  assert(0 <= i && i < N);
  return k * N + table[i];
}

struct Term {
  int mask, edge[5];
  double prob;
  U value;
};
struct Merge {
  int i, j, bit;
};
struct Plan {
  vector<Merge> merges;
  int order[D];
};
struct Atom {
  int index;
  S coeff;
};
struct Solver {
  vector<Term> T;
  vector<vector<pair<int, int>>> swaps;
  vector<Plan> plans;
  int index[1 << D], section, base[D];
  void init() {
    fill(index, index + (1 << D), -1);
    int m, n;
    cin >> m >> n;
    for (int i = 0; i < m; i++) {
      Term c{};
      cin >> c.mask;
      index[c.mask] = i;
      int j = 0;
      for (int k = 0; k < D; k++)
        if (c.mask >> k & 1)
          c.edge[j++] = k;
      assert(j == 5);
      T.push_back(c);
    }
    swaps.resize(E);
    for (int k = 0; k < E; k++)
      for (int i = 0; i < m; i++) {
        int t = T[i].mask;
        if ((t >> k & 1) && !(t >> E & 1) &&
            index[t ^ (1 << k) ^ (1 << E)] >= 0)
          swaps[k].emplace_back(i, index[t ^ (1 << k) ^ (1 << E)]);
      }
    for (int k = 0; k < n; k++) {
      Plan p;
      for (int &z : p.order)
        cin >> z;
      map<int, int> active;
      for (int i = 0; i < m; i++)
        active[T[i].mask] = i;
      for (int j = D - 1; j >= 0; j--) {
        map<int, int> next;
        for (auto [t, i] : active) {
          int b = t & ~(1 << p.order[j]);
          if (next.count(b))
            p.merges.push_back({next[b], i, j});
          else
            next[b] = i;
        }
        active.swap(next);
      }
      assert((int)p.merges.size() == m - 1);
      plans.push_back(move(p));
    }
    cin >> section;
    for (int &v : base)
      cin >> v;
    cin >> Stirling;
    for (int k = 0; k < N; k++)
      cin >> low[k] >> high[k] >> powers[k];
    assert(cin);
  }
  // Trial Gibbs law on cotrees, shifted in logarithmic lengths.
  // Its numerical precision does not enter the verification.
  void tilt(const int a[D]) {
    double x[D], y[D], target[D], der[E], hess[E][E];
    for (int j = 0; j < D; j++)
      target[j] = a[j] / 15., x[j] = log(a[j] / double(15 - a[j]));
    for (int r = 0; r < 45; r++) {
      for (int j = 0; j < D; j++)
        y[j] = exp(x[j]);
      double M = 0;
      fill(der, der + E, 0.);
      memset(hess, 0, sizeof hess);
      for (auto &t : T) {
        double u = 1;
        for (int j : t.edge)
          u *= y[j];
        t.prob = u;
        M += u;
        for (int k = 0; k < 5; k++) {
          int i = t.edge[k];
          if (i == E)
            break;
          der[i] += u;
          for (int l = 0; l <= k; l++)
            hess[i][t.edge[l]] += u;
        }
      }
      double norm = 0;
      for (int i = 0; i < E; i++) {
        der[i] /= M;
        norm = max(norm, abs(der[i] - target[i]));
        for (int j = 0; j <= i; j++)
          hess[i][j] = hess[i][j] / M - der[i] * der[j];
      }
      if (norm < 1e-10) {
        for (auto &t : T)
          t.prob /= M;
        return;
      }
      double dx[E];
      for (int i = 0; i < E; i++) {
        dx[i] = target[i] - der[i];
        for (int j = 0; j <= i; j++) {
          double z = hess[i][j];
          for (int k = 0; k < j; k++)
            z -= hess[i][k] * hess[j][k];
          if (i == j) {
            assert(z > 0);
            hess[i][i] = sqrt(z);
          } else {
            hess[i][j] = z / hess[j][j];
            dx[i] -= hess[i][j] * dx[j];
          }
        }
        dx[i] /= hess[i][i];
      }
      double u = 0, v = 0;
      for (int i = E - 1; i >= 0; i--) {
        for (int j = i + 1; j < E; j++)
          dx[i] -= hess[j][i] * dx[j];
        dx[i] /= hess[i][i];
        u = max(u, dx[i]);
        v = min(v, dx[i]);
      }
      double d = 1 / max(1., (u - v) / 3);
      for (int i = 0; i < E; i++)
        x[i] += dx[i] * d;
    }
    assert(false);
  }
  // Correct each of eleven marginals by exchanging one edge with
  // the last. Check total and all twelve final marginals from scratch.
  void balance(const int a[D]) {
    U sum = 0, s[D] = {};
    int top = 0;
    for (int i = 0; i < (int)T.size(); i++) {
      auto &t = T[i];
      assert(t.prob >= 0 && t.prob <= 1);
      t.value = max<U>(1, U(t.prob * total + 0.5));
      sum += t.value;
      if (t.value > T[top].value)
        top = i;
      for (int j : t.edge)
        s[j] += t.value;
    }
    for (int j : T[top].edge)
      s[j] += total - sum;
    T[top].value += total - sum;
    for (int k = 0; k < E; k++) {
      S d = S(a[k] * scale) - S(s[k]);
      U best = 0;
      int i = -1, j = -1;
      for (auto [u, v] : swaps[k]) {
        U donor = T[d < 0 ? u : v].value;
        if (donor > best)
          best = donor, i = u, j = v;
      }
      assert(best > U(abs(d)));
      T[i].value += d;
      T[j].value -= d;
    }
    fill(s, s + D, 0);
    sum = 0;
    for (auto &t : T) {
      assert(t.value > 0 && t.value <= total - sum);
      sum += t.value;
      for (int j : t.edge)
        s[j] += t.value;
    }
    assert(sum == total);
    for (int j = 0; j < D; j++)
      assert(s[j] == a[j] * scale);
  }
  // Search over a small deterministic list of edge orders.
  double trial(Plan const &p) {
    double v[512], h[D] = {};
    for (int i = 0; i < (int)T.size(); i++)
      v[i] = T[i].value;
    for (auto [i, j, k] : p.merges) {
      double a = v[i], b = v[j];
      v[i] = a + b;
      h[k] += a * b / v[i];
    }
    double f = 0;
    for (int k = 0; k < E; k++) {
      double x = h[k] / (2 * scale);
      f += 0.5 * log(2 * M_PI / x) + 1 / (12 * x);
    }
    return f;
  }
  // From here all error estimates are one-sided and exact.
  W certify(const Plan &p) {
    U v[512], h[D] = {};
    Z H = 0;
    for (int i = 0; i < (int)T.size(); i++) {
      v[i] = T[i].value;
      H += Z(v[i]) * binary(v[i], high);
    }
    H -= Z(total) * binary(total, low);
    assert(H < 0);
    S upper = S(H / (2 * scale)); // truncates toward zero
    for (auto [i, j, k] : p.merges) {
      U a = v[i], b = v[j];
      assert(a && b && a + b <= total);
      v[i] = a + b;
      h[k] += U(W(a) * b / (a + b));
    }
    for (int k = 0; k < E; k++) {
      assert(h[k] >= scale / 4096 && h[k] < total);
      S logh = binary(h[k], low) - (K + 1) * N;
      S logcirc = binary(44, high) - binary(7, low);
      assert(logcirc > logh);
      upper += (logcirc - logh + 1) / 2;
      upper += S((Stirling * (2 * W(scale)) + h[k] - 1) / h[k]);
    }
    assert(-100 * N <= upper && upper < 0);
    int shift = (-upper + N - 1) / N;
    U y = powers[upper + shift * N];
    if (shift <= 52)
      return W(y) << (52 - shift);
    return (y + (U(1) << (shift - 52)) - 1) >> (shift - 52);
  }
  W bound(int code) {
    int a[D], z = 22;
    for (int i = 0; i < E; i++) {
      int j = i == section ? E : i;
      a[j] = base[j] + 2 * (code % 5);
      z -= code % 5;
      code /= 5;
    }
    a[section] = base[section] + 2 * z;
    assert(0 <= z && z <= 4);
    tilt(a);
    balance(a);
    double best = 1000;
    int pos = -1;
    for (int j = 0; j < (int)plans.size(); j++) {
      double v = trial(plans[j]);
      if (v < best)
        best = v, pos = j;
    }
    assert(pos >= 0);
    return certify(plans[pos]);
  }
};
int main(int argc, char **argv) {
  Solver s;
  s.init();

  assert(argc == 2);
  ifstream src(argv[1], ios::binary);
  assert(src);
  vector<Atom> data;
  Atom a;
  while (src.read((char *)&a.index, 4)) {
    src.read((char *)&a.coeff, 8);
    assert(src && 0 <= a.index && a.index < 48828125 && a.coeff &&
           abs(a.coeff) < (S(1) << 38));
    data.push_back(a);
  }
  assert(src.eof());
  W total_sum = 0;
#pragma omp parallel firstprivate(s)
  {
    W local = 0;
#pragma omp for schedule(dynamic, 32)
    for (int i = 0; i < (int)data.size(); i++) {
      auto a = data[i];
      W v = s.bound(a.index);
      assert(v < (W(1) << 88));
      W increment = v * abs(a.coeff);
      assert(~W(0) - local >= increment);
      local += increment;
    }
#pragma omp critical
    {
      assert(~W(0) - total_sum >= local);
      total_sum += local;
    }
  }
  cout << data.size() << " " << U(total_sum >> 64) << " " << U(total_sum)
       << "\n";
}
