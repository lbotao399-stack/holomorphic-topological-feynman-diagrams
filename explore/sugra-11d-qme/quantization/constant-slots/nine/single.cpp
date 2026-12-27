// Single distinguished Taylor wave. Six-argument tests at degrees one and two
// with highest first part 9, 10, 11 or 12. C++20, one thread.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <unordered_map>
#include <vector>

using namespace std;
using Tri = array<int, 3>;
using Index = array<int, 6>;
struct Field {
  Tri w, v;
  int s;
};
vector<Field> fields;
map<Tri, vector<int>> fid;
#ifdef NDEBUG
#error Enable assertions
#endif
#ifndef PRIME
#define PRIME 1009
#endif
constexpr int P = PRIME;
static_assert(P == 1009 || P == 1013);
int L = 9, h = 1, a = 4, S = 1, D, C, mode, inv[1100];
inline int red(int n) {
  int x = n % P;
  return x < 0 ? x + P : x;
}
inline Tri shift(Tri w, int i, int j) {
  ++w[i];
  if (j >= 0)
    --w[j];
  return w;
}
// Taylor monomials in the divergence-free basis. Field numbers 0..10
// are the three constants and the eight linear fields.
void init() {
  for (int i = 1; i < P; i++)
    for (int j = 1; j < P; j++)
      if (i * j % P == 1) {
        inv[i] = j;
        break;
      }
  for (int m = 0; m <= 8; m++)
    for (int i = -1; i <= m; i++)
      for (int j = -1; j <= m - i; j++) {
        Tri w{i, j, m - 1 - i - j};
        int z = -1;
        for (int k = 0; k < 3; k++)
          if (w[k] < 0)
            z = z == -1 ? k : -2;
        if (z == -2)
          continue;
        for (int v = 0; v < 3; v++)
          if (z < 0 ? v != 2 : v == z) {
            Tri x{};
            x[v] = 1;
            if (z < 0)
              x[2] = red(-(w[v] + 1) * inv[w[2] + 1]);
            fid[w].push_back(int(fields.size()));
            fields.push_back({w, x, m - 1});
          }
      }
  assert(fields.size() < 512);
}
template <class F> void split(Tri w, Tri b, F fn) {
  auto it = fid.find(w);
  if (it == fid.end()) {
    assert(red(b[0]) == 0 && red(b[1]) == 0 && red(b[2]) == 0);
    return;
  }
  for (int k = 0; k < int(it->second.size()); k++) {
    int j = it->second[k];
    int b0 =
        it->second.size() == 1 ? find(w.begin(), w.end(), -1) - w.begin() : k;
    if (int x = red(b[b0]))
      fn(j, x);
  }
}
template <class F> void bracket(int i, int j, F fn) {
  const auto &x = fields[i], &y = fields[j];
  int u = 0, v = 0;
  Tri w, b;
  for (int k = 0; k < 3; k++) {
    u += x.v[k] * y.w[k];
    v += y.v[k] * x.w[k];
    w[k] = x.w[k] + y.w[k];
  }
  for (int k = 0; k < 3; k++)
    b[k] = u * y.v[k] - v * x.v[k];
  split(w, b, fn);
}
// Infinitesimal pushforward by E(1,j), using zero-based matrix positions.
template <class F> void move(int i, int j, F fn) {
  const auto &x = fields[i];
  Tri b;
  for (int k = 0; k < 3; k++)
    b[k] = (k == 0 ? x.v[j] : 0) - (x.w[0] + int(k == 0)) * x.v[k];
  split(shift(x.w, j, 0), b, fn);
}
// Alternate the strict arguments, then project the other arguments
// to the chosen one-dimensional character of a permutation subgroup.
inline int canon(Index &x, int k) {
  int sign = 1;
  auto anti = [&](int start, int end) {
    for (int i = start; i < end; i++)
      for (int j = start; j < i; j++) {
        if (x[i] == x[j])
          return false;
        if (x[i] < x[j]) {
          swap(x[i], x[j]);
          sign = -sign;
        }
      }
    return true;
  };
  if (!anti(0, k))
    return 0;
  if (a == 4 && mode == 3) {
    if (!anti(k, k + 4))
      return 0;
    return sign;
  }
  bool rev = (mode == 2);
  for (int j = k; j + 1 < k + a; j += 2) {
    if (x[j] > x[j + 1]) {
      swap(x[j], x[j + 1]);
      if (rev)
        sign = -sign;
    } else if (rev && x[j] == x[j + 1])
      return 0;
  }
  if (a == 4) {
    auto p = pair(x[k], x[k + 1]), q = pair(x[k + 2], x[k + 3]);
    if (p > q) {
      swap(x[k], x[k + 2]);
      swap(x[k + 1], x[k + 3]);
      if (mode)
        sign = -sign;
    }
    if (p == q && mode)
      return 0;
  }
  return sign;
}
uint64_t key(const Index &x, int n, int u) {
  uint64_t z = u;
  for (int j = 0; j < n; j++)
    z = (z << 9) + x[j];
  return z;
}
struct State {
  Index x;
  int u, s;
};
// The first row of a frame is the distinguished momentum. The basis
// labels here keep only the remaining arguments and the polarization.
struct Basis {
  int k, n;
  unordered_map<uint64_t, int> lookup;
  vector<State> vec;
  void rec(Index &x, int p, Tri w, int u, int s) {
    int start = 0;
    if (p < k) {
      start = p ? x[p - 1] + 1 : 11;
    } else if (mode == 3 && p > k)
      start = x[p - 1] + 1;
    else if ((p - k) % 2)
      start = x[p - 1] + (mode == 2);
    else if (a == 4 && p == k + 2)
      start = x[k];
    if (p == n - 1) {
      auto it = fid.find(w);
      if (it == fid.end())
        return;
      for (int v : it->second)
        if (v >= start) {
          x[p] = v;
          Index y = x;
          if (canon(y, k) == 1 && x == y) {
            lookup.emplace(key(x, n, u), vec.size());
            vec.push_back({x, u, s});
          }
        }
      return;
    }
    int rem = w[0] + w[1] + w[2] - 2 * max(0, k - p - 1) + (n - p - 1);
    for (int j = start; j < int(fields.size()) && fields[j].s <= rem; j++) {
      Tri w1;
      bool good = true;
      for (int i = 0; i < 3; i++) {
        w1[i] = w[i] - fields[j].w[i];
        if (w1[i] < -(n - 1 - p))
          good = false;
      }
      if (!good)
        continue;
      x[p] = j;
      rec(x, p + 1, w1, u, s);
    }
  }
  explicit Basis(int k) : k(k), n(k + a) {
    for (int s = k - a; s <= S; s++)
      for (int u = 1; u <= 2; u++) {
        Tri w{s - 1 - D, D - C + int(u == 1), C + int(u == 2)};
        Index x{};
        rec(x, 0, w, u, s);
      }
    assert(lookup.size() == vec.size());
  }
};
using Row = vector<pair<int, int>>;
// Chain transpose. Merging with the distinguished wave adds the
// strictly weight-raising part on cochains.
void boundary(const State &st, Basis &out, Row &r, bool active) {
  const auto &[x, u, s] = st;
  int k = out.k, n = out.n;
  auto emit = [&](Index y, int l, int c) {
    c = red(c * canon(y, k));
    if (!c)
      return;
    auto it = out.lookup.find(key(y, n, l));
    assert(it != out.lookup.end());
    r.push_back({it->second, c});
  };
  for (int i = 0; i <= k; i++) {
    Index y{};
    for (int j = 0; j < n; j++)
      y[j] = x[j + (j >= i)];
    for (int j = i + 1; j <= n; j++) {
      bracket(x[i], x[j], [&](int b, int c) {
        Index z = y;
        z[j - 1] = b;
        emit(z, u, (i % 2 ? 1 : -1) * c);
      });
    }
    if (!active)
      continue;
    const auto &V = fields[x[i]];
    int r0 = L - (s - 1 - D - V.w[0]);
    for (int t = 0; t < 3; t++)
      if (V.v[t]) {
        Tri a1 = shift(V.w, t, -1);
        int c = (i % 2 ? 1 : -1) * V.v[t];
        if (t != 0) {
          if (!a1[u])
            continue;
          c = -c * a1[u];
          --a1[u];
        }
        for (int z = 0; z < a1[0]; z++)
          c = red(c * (r0 - z));
        auto dyn = [&](auto &&self, Index Y, int level, int v) -> void {
          if (level == a1[1] + a1[2]) {
            emit(Y, t ? t : u, v);
            return;
          }
          for (int j = 0; j < n; j++)
            move(Y[j], 1 + int(level >= a1[1]), [&](int b, int d) {
              Index Z = Y;
              Z[j] = b;
              self(self, Z, level + 1, red(v * d));
            });
        };
        dyn(dyn, y, 0, c);
      }
  }
}

struct Pivot {
  int row, p, scale;
  Row act;
};
// Sparse monotone set of previous pivot numbers. Every pivot can
// involve later pivots only, so reducing in order needs a single visit.
struct Waiting {
  vector<uint64_t> low, mid, top;
  uint64_t tail = 0;
  Waiting(int n)
      : low((n + 63) / 64), mid((n + 4095) / 4096), top((n + 262143) / 262144) {
    assert(top.size() <= 64);
  }
  void put(int x) {
    int i = x >> 6, j = i >> 6, k = j >> 6;
    low[i] |= 1ULL << (x & 63);
    mid[j] |= 1ULL << (i & 63);
    top[k] |= 1ULL << (j & 63);
    tail |= 1ULL << k;
  }
  int pop() {
    int k = __builtin_ctzll(tail), j = (k << 6) + __builtin_ctzll(top[k]);
    int i = (j << 6) + __builtin_ctzll(mid[j]),
        x = (i << 6) + __builtin_ctzll(low[i]);
    if ((low[i] &= low[i] - 1) == 0 && (mid[j] &= mid[j] - 1) == 0 &&
        (top[k] &= top[k] - 1) == 0)
      tail &= tail - 1;
    return x;
  }
  void clear() {
    while (tail)
      pop();
  }
};
// Sparse elimination records the pivot operations. A discarded
// expensive row contributes nothing to the lower bound.
struct Rank {
  vector<Pivot> log;
  Row temp;
  vector<int> stamp, live, occ, pri;
  vector<int> index;
  Waiting delay;
  int n;
  vector<Row> piv;
  vector<int> mask, dens;
  int count = 0;
  Rank(int n)
      : stamp(n), occ(n), pri(n), delay(n), n(n), piv(n), mask(n), dens(n) {}
  int add(Row &r, int cutoff, int row = -1) {
    temp.clear();
    live.clear();
    delay.clear();
    auto term = [&](int i, int v) {
      if (mask[i] == 0) {
        mask[i] = 1;
        live.push_back(i);
        if (stamp[i]) {
          delay.put(stamp[i] - 1);
        }
      }
      dens[i] = red(dens[i] + v);
    };
    for (auto [i, v] : r)
      term(i, v);
    int p = -1;
    unsigned work = 0;
    while (delay.tail) {
      int i = index[delay.pop()], x = dens[i];
      if (!x || piv[i].empty())
        continue;
      dens[i] = 0;
      if (row >= 0)
        temp.emplace_back(i, x);
      for (auto [k, c] : piv[i])
        if (k != i) {

          term(k, -c * x);
        }
      work += piv[i].size();
      if (work > cutoff * 150) {
        p = -2;
        break;
      }
    }
    if (p != -2) {
      int d = 0;
      for (int i : live)
        if (dens[i]) {
          assert(piv[i].empty());
          d++;
          if (p < 0 || pri[i] > pri[p] ||
              (pri[i] == pri[p] &&
               (occ[i] < occ[p] || (occ[i] == occ[p] && i > p))))
            p = i;
        }
      if (d > cutoff)
        p = -2;
      if (p >= 0) {
        stamp[p] = ++count;
        index.push_back(p);
        int c = inv[dens[p]];
        piv[p].reserve(d);
        if (row >= 0)
          log.push_back({row, p, c, temp});
        for (int i : live)
          if (dens[i])
            piv[p].push_back({i, red(c * dens[i])});
      }
    }
    for (int i : live)
      mask[i] = dens[i] = 0;
    return p;
  }
};
void clean(Row &r) {
  sort(r.begin(), r.end());
  int j = 0;
  for (auto [i, v] : r) {
    if (j && r[j - 1].first == i) {
      int q = red(r[j - 1].second + v);
      if (q)
        r[j - 1].second = q;
      else
        --j;
    } else
      r[j++] = {i, v};
  }
  r.resize(j);
}
// Extend the chosen preserving minor to the full map. Its diagonal
// blocks stay unchanged. Use the remaining rows on its kernel.
bool schur(Basis &A, Basis &B, Basis &Y, const vector<int> &skip, Rank &inc,
           int low) {
  int n = B.vec.size(), m = Y.vec.size();
  int b = n - low - inc.count;
  int before = h == 2 ? Basis(0).vec.size() : 0;
  if (h == 2)
    printf(" %d", before);
  int goal = b - (int(A.vec.size()) - before - low);
  if (goal < 0 || goal > b) {
    printf(" mismatch %d %d", goal, b);
    return false;
  }
  printf(" %d %d", inc.count, goal);
  if (!goal)
    return true;
  if (b > 1500 || int64_t(n) * b > 205000000)
    return false;
  vector<int> rm(m);
  for (auto &r : inc.log)
    rm[r.row] = 1;
  vector<int> matrix(n * b), tmp(b);
  auto val = [&](int i) { return matrix.data() + i * b; };
  auto add = [&](int *dest, int x, int i) {
    int *f = val(i);
    for (int j = 0; j < b; j++)
      dest[j] += x * f[j];
  };
  auto norm = [&](int *dest, int scale) {
    for (int j = 0; j < b; j++)
      dest[j] = red(red(dest[j]) * scale);
  };
  int coeff = 0;
  for (int i = 0; i < n; i++)
    if (!skip[i] && !inc.stamp[i])
      val(i)[coeff++] = 1;
  assert(coeff == b);
  bool good = true;
  for (int l = L; l <= 12; l++) {
    const int saved = L;
    L = l;
    Rank W(b);
    for (int s = h - a; s <= S; s++) {
      for (const Pivot &t : inc.log)
        if (B.vec[t.p].s == s) {
          int *p = val(t.p);
          fill(p, p + b, 0);
          Row d;
          boundary(Y.vec[t.row], B, d, true);
          clean(d);
          int nr = 0;
          for (auto [i, v] : d)
            if (B.vec[i].s < s) {
              add(p, -v, i);
              if (++nr % 1024 == 0)
                norm(p, 1);
            }
          for (auto [i, v] : t.act) {
            add(p, -v, i);
            if (++nr % 1024 == 0)
              norm(p, 1);
          }
          norm(p, t.scale);
        }
      for (auto it = inc.log.rbegin(); it != inc.log.rend(); ++it)
        if (B.vec[it->p].s == s) {
          int *p = val(it->p);
          int nr = 0;
          for (auto [i, v] : inc.piv[it->p])
            if (i != it->p) {
              add(p, -v, i);
              if (++nr % 1024 == 0)
                norm(p, 1);
            }
          norm(p, 1);
        }
    }
    for (int i = 0; i < m; i++) {
      if (!rm[i] && W.count >= goal)
        continue;
      Row d;
      boundary(Y.vec[i], B, d, true);
      clean(d);
      fill(tmp.begin(), tmp.end(), 0);
      int nr = 0;
      for (auto [j, v] : d) {
        add(tmp.data(), v, j);
        if (++nr % 1024 == 0)
          norm(tmp.data(), 1);
      }
      Row t;
      for (int j = 0; j < b; j++)
        if (int x = red(tmp[j]))
          t.emplace_back(j, x);
      if (rm[i])
        assert(t.empty());
      else if (!t.empty())
        W.add(t, 5000);
    }

    if (W.count < goal)
      good = false;
    L = saved;
  }
  return good;
}

void test(Basis &A, Basis &B, Basis &Y, int cap) {
  vector<int> skip(B.vec.size());
  Rank out(A.vec.size());
  vector<pair<int, Row>> Z;
  for (int i = 0; i < int(B.vec.size()); i++) {
    Row r;
    boundary(B.vec[i], A, r, false);
    clean(r);
    if (!r.empty())
      Z.emplace_back(i, std::move(r));
  }
  auto id = [](Basis &Q, int i) {
    return h == 2 ? -fields[Q.vec[i].x[Q.n - 1]].s : 0;
  };
  for (int i = 0; i < int(A.vec.size()); i++)
    out.pri[i] = id(A, i);
  stable_sort(Z.begin(), Z.end(), [&](auto &x, auto &y) {
    return pair(id(B, x.first), x.second.size()) <
           pair(id(B, y.first), y.second.size());
  });
  for (int c : (h == 1              ? vector<int>{8, 40, 150}
                : D <= -2 || D == 4 ? vector<int>{20, 150}
                                    : vector<int>{24, 250, 1000}))
    for (auto &[i, r] : Z)
      if (!skip[i] && !r.empty()) {
        int k = out.add(r, c);
        if (k >= 0)
          skip[i] = 1;
        if (k != -2)
          r.clear();
      }
  out.piv.clear();
  Z.clear();
  Rank inc(B.vec.size());
  vector<pair<int, Row>> rows;
  int q = -1;
  for (auto &t : Y.vec) {
    ++q;
    Row r;
    boundary(t, B, r, false);
    clean(r);
    r.erase(
        remove_if(r.begin(), r.end(), [&](auto &x) { return skip[x.first]; }),
        r.end());
    if (mode == 2 || h == 2)
      for (auto [i, v] : r)
        inc.occ[i]++;
    if (!r.empty())
      rows.emplace_back(q, std::move(r));
  }
  for (int i = 0; i < int(B.vec.size()); i++)
    inc.pri[i] = id(B, i);
  stable_sort(rows.begin(), rows.end(), [&](const auto &x, const auto &y) {
    return pair(id(Y, x.first), x.second.size()) <
           pair(id(Y, y.first), y.second.size());
  });
  for (int c : (h == 1 ? vector<int>{4, 8, 16, 32, 64, 128, 256, 512}
                : D <= -2 || D == 4 ? vector<int>{32, 120, 420}
                                    : vector<int>{64, 320, 1200, 4000})) {
    if (c > cap)
      break;
    int ms = 0;
    for (auto &[idx, r] : rows)
      if (!r.empty()) {
        int k = inc.add(r, c, idx);
        if (k != -2)
          r.clear();
        else
          ms++;
        if (int(B.vec.size()) - inc.count - out.count <
            ((h == 1 || D <= -2 || D == 4) ? 1 : 220))
          break;
      }

    if (!ms || int(B.vec.size()) - inc.count - out.count <=
                   ((h == 1 || D <= -2 || D == 4) ? 125 : 450))
      break;
  }
  rows.clear();
  A.lookup.clear();
  Y.lookup.clear();
  bool ok = schur(A, B, Y, skip, inc, out.count);
  assert(ok);
  printf(" exact\n");
  fflush(stdout);
}
int main(int argc, char **argv) {
  init();
  if (argc > 1) {
    assert((argc == 2 || argc == 4) && atoi(argv[1]) == 2);
    h = 2;
    a = 3;
    printf("prime %d\nD mode S previous middle next degree-zero preserving "
           "additional\n",
           P);
    for (int d = -6; d <= 4; d++)
      for (int j : {0, 2}) {
        if (argc == 4 && (atoi(argv[2]) != d || atoi(argv[3]) != j))
          continue;
        mode = j;
        D = d;
        C = D >= 0 ? D / 2 : (D - 1) / 2;
        S = D == 4 ? 2 : 3;
        Basis A(h - 1), B(h), Y(h + 1);
        printf("%d %d %d %zu %zu %zu", D, mode, S, A.vec.size(), B.vec.size(),
               Y.vec.size());
        test(A, B, Y, 4000);
      }
    return 0;
  }
  printf("prime %d\nD mode incoming middle next preserving additional\n", P);
  for (D = -6; D <= 1; D++)
    for (mode = 0; mode < 4; mode++) {
      C = (D >= 0 ? D / 2 : (D - 1) / 2);
      Basis A(h - 1), B(h), Y(h + 1);
      printf("%d %d %zu %zu %zu", D, mode, A.vec.size(), B.vec.size(),
             Y.vec.size());
      test(A, B, Y, 4000);
    }
}
