#include "pivot.hpp"
#include <memory>
// Scalar rank-three regular frame. Words exclude x,y and f. Prefix 0 stands
// for x l / f, positive p stands for x y / f^p.
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <set>
#include <map>
#include <numeric>
#include <unordered_map>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <string>
#include <functional>
#include <stdexcept>
#include <sstream>
#include <ctime>
using namespace std;
#define ck(x)                                                                                  \
  do {                                                                                         \
    if (!(x))                                                                                  \
      throw runtime_error(string(#x) + " failed at line " + to_string(__LINE__));              \
  } while (0)
using Word = u16string;
using Id = char16_t;
enum Kind { A, D, Y };
constexpr Id code(int k, int v, int w) { return (k + 1) * 4096 + 64 * v + w; }
constexpr int kind(Id i) { return i / 4096 - 1; }
constexpr int iv(Id i) { return (i >> 6) & 63; }
constexpr int iw(Id i) { return i & 63; }
constexpr Id X = code(A, 0, 0), J = code(D, 0, 0), B = code(A, 1, 0), C = code(D, 1, 0),
             F = code(Y, 0, 1), L = code(Y, 1, 1), U = code(Y, 0, 2);
int signedlen(const Word &a, int n) { return int(a.size()) - n + (a[0] ? 1 - a[0] : 0); }
string show(Word const &a) {
  ostringstream s;
  s << int(a[0]) << ":";
  for (size_t j = 1; j < a.size(); j++)
    s << " " << "ADY"[kind(a[j])] << iv(a[j]) << "," << iw(a[j]);
  return s.str();
}
struct Profile {
  int T, n, h, lo, hi, pmin, pmax, mode;
  bool basic;
};
struct Builder {
  Profile r;
  vector<Word> words;
  vector<Id> letters[2];
  int a, b, V, W, M, p0, spec;
  Word curr;
  map<array<int, 4>, vector<Word>> parts;
  vector<Word> &even(int k, int v, int w, int mincost) {
    array<int, 4> key = {k, v, w, mincost};
    if (auto f = parts.find(key); f != parts.end())
      return f->second;
    auto &out = parts[key];
    if (!k) {
      if (!v && !w)
        out.emplace_back();
      return out;
    }
    for (int i = 0; i <= v; i++)
      for (int j = max(1, mincost - i); j <= w - k + 1; j++) {
        if (v + w - i - j < (k - 1) * mincost)
          continue;
        Id c = code(Y, i, j);
        for (auto &t : even(k - 1, v - i, w - j, mincost)) {
          if (!t.empty() && t.front() < c)
            continue;
          out.push_back(Word(1, c) + t);
        }
      }
    return out;
  }
  void finish(int v, int m) {
    int s = m - M;
    if (s < r.lo || s > r.hi)
      return;
    int ul = spec ? min(r.pmax, max(1, (v + W - 3 * s) / 2)) : 0;
    for (int p = p0; p <= ul; p++) {
      int k = s + p, u = W + p, c = 2 + (p > 1);
      if (k < 0 || u < k || v + u < c * k)
        continue;
      curr[0] = p;
      for (auto const &tail : even(k, v, u, c))
        words.push_back(curr + tail);
    }
  }
  int mincost[2][20][2000];
  void ext(int k, int start, int left, int v, int m) {
    int rem = k == A ? b - spec : 0;
    int upper = min(r.hi, (v + W - spec) / 2);
    if (m > upper + M ||
        m * 2 + mincost[k][left][start] + mincost[D][rem][0] > 2 * M + v + W - spec)
      return;
    if (!left) {
      if (k == A)
        ext(D, 0, rem, v, m);
      else
        finish(v, m);
      return;
    }
    auto &ls = letters[k];
    for (int i = start; i + left <= (int)ls.size(); i++) {
      Id c = ls[i];
      int z = iv(c), q = iw(c);
      if (m * 2 + z + 2 * q + mincost[k][left - 1][i + 1] + mincost[D][rem][0] >
          2 * M + v + W - spec)
        break;
      if (z > v || m + q > upper + M)
        continue;
      curr.push_back(c);
      ext(k, i + 1, left - 1, v - z, m + q);
      curr.pop_back();
    }
  }
  Builder(Profile p) : r(p) {
    if (r.n < 1)
      return;
    ck((2 * r.T - 5 + r.h + r.n) % 4 == 0 && r.n < 19);
    M = (2 * r.T - 5 + r.h + r.n) / 4;
    int limit = 2 * M + r.n + r.T;
    ck(limit < 63);
    for (int k : {A, D}) {
      auto &ls = letters[k];
      for (int c = 1; c <= limit; c++)
        for (int q = c / 2; q >= 0; q--) {
          Id id = code(k, c - 2 * q, q);
          if (id != B || !r.basic)
            ls.push_back(id);
        }
      int N = ls.size();
      ck(N < 1999);
      for (int l = 0; l <= r.n; l++)
        for (int i = N; i >= 0; i--) {
          mincost[k][l][i] =
              (!l          ? 0
               : i + l > N ? 1000
                           : mincost[k][l - 1][i + 1] + iv(ls[i]) + 2 * iw(ls[i]));
        }
    }
    for (spec = 0; spec <= 1; spec++) {
      if (!spec && (r.mode == 2 || r.pmin > 1))
        continue;
      if (spec && r.mode == 1)
        continue;
      p0 = spec ? r.pmin : 0;
      for (b = spec; b < r.n; b++) {
        a = r.n - b;
        V = (3 * r.n - 2 * b + r.h - 5) / 2;
        W = (2 * r.T + 5 - r.h - r.n + 2 * b) / 2;
        ck(2 * V == 3 * r.n - 2 * b + r.h - 5 && V + W == r.T + r.n);
        if (V < 1 - spec)
          continue;
        curr = Word(1, 0);
        int start = words.size();
        ext(A, 0, a - 1, V - 1 + spec, 0);
        // Sort exterior letters by code, keeping commuting letters at the end.
        for (int i = start; i < int(words.size()); i++)
          sort(words[i].begin() + 1, words[i].begin() + r.n - spec);
      }
    }
  }
};
Profile args(int argc, char **argv) {
  ck(argc >= 4);
  int x[9] = {11, 3, 0, -40, 40, 1, 40, 0, 1};
  for (int i = 1; i <= 9 && i < argc; i++)
    x[i - 1] = stoi(argv[i]);
  return {x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7], bool(x[8])};
}
int counts(int argc, char **argv) {
  Profile r = args(argc, argv);
  auto b = make_unique<Builder>(r);
  map<int, array<int, 3>> counts;
  array<int, 3> sum{};
  for (auto const &a : b->words) {
    int k = min(2, int(a[0]));
    counts[signedlen(a, r.n)][k]++;
    sum[k]++;
  }
  for (auto &[l, v] : counts)
    cout << l << " " << v[0] << " " << v[1] << " " << v[2] << endl;
  for (auto v : sum)
    cout << v << " ";
  cout << b->words.size() << endl;
  return 0;
}
struct Triple {
  Id a, b;
  int c;
};
vector<Triple> linear[16384];
int invs[96];
void generate(Id j, bool basic) {
  auto &ls = linear[j];
  if (!ls.empty())
    return;
  int t = kind(j), p = iv(j), s = iw(j);
  if (t == Y) {
    for (int v = 1 + basic; v <= p + 1; v++)
      ls.push_back({code(A, v, 0), code(Y, p + 1 - v, s), md(-p - 1 - v * s * invs[2])});
    for (int v = 1; v <= p; v++)
      ls.push_back({code(D, v, 0), code(Y, p - v, s + 1), md(-s - 1)});
  } else {
    for (int v = 0; v <= p + 1; v++)
      for (int w = 0; w <= s; w++) {
        int i = p + 1 - v, h = s - w;
        Id a = code(A, v, w), b = code(t, i, h);
        if (a >= b || a == X || b == J || (basic && (a == B || b == B)))
          continue;
        int c = t == A ? (s + 1) * (v * invs[w + 1] - i * invs[h + 1])
                       : v * (2 * h + 1) * invs[2 * w + 2] - i;
        if (md(c))
          ls.push_back({a, b, md(c)});
      }
  }
}
void append(Word &z, Id c) { z.insert(lower_bound(z.begin() + 1, z.end(), c), c); }
int addext(Word &z, Id c) {
  auto e = lower_bound(z.begin() + 1, z.end(), c);
  if (e != z.end() && *e == c)
    return 0;
  int a = (e - z.begin()) & 1 ? 1 : -1;
  z.insert(e, c);
  return a;
}
struct Diagonal {
  Profile r;
  template <class Emit> void operator()(Word const &w, Emit emit) {
    int type = w[0] > 0, p = w[0];
    bool skip = type == 0 || p == 1;
    int sg = type ? 1 : -1;
    for (int i = 1; i < int(w.size()); i++) {
      Id j = w[i];
      int t = kind(j);
      auto u = w;
      u.erase(i, 1);
      generate(j, r.basic);
      for (auto [a, b, c] : linear[j]) {
        if (b == F || (!skip && (b == L || b == U)))
          continue;
        auto z = u;
        int s = (t == Y ? (type ? 1 : -1) : sg) * c;
        if (t == Y)
          append(z, b);
        else
          s *= addext(z, b);
        if (s)
          s *= addext(z, a);
        if (s)
          emit(z, md(s));
      }
      if (!type && !r.mode) {
        int v = iv(j), s = iw(j);
        auto tangent = [&](Id a, Id b, int c) {
          auto z = u;
          z[0] = 1;
          if (t == Y)
            append(z, b);
          else
            c *= ((i & 1) ? 1 : -1) * addext(z, b);
          if (c) {
            append(z, a);
            emit(z, md(c));
          }
        };
        tangent(U, code(t, v + 1, s), -2 * (v + 1));
        if (t == D)
          tangent(L, code(A, v + 1, s), (v + 1) * invs[2 * s + 2]);
        if (t == Y)
          tangent(L, code(Y, v, s + 1), s + 1);
      }
      if (t != Y)
        sg = -sg;
    }
    if (type && !r.basic) {
      auto u = w;
      int s = addext(u, B);
      if (s)
        emit(u, md(s * 3 * invs[2] * (p + 1)));
    }
  }
};
struct Hash {
  size_t operator()(Word const &a) const {
    return hash<string_view>{}(string_view((const char *)a.data(), 2 * a.size()));
  }
};
using Basis = vector<Word>;
#include "nonlinear.hpp"
int method = 0;
int db(Word const &w) {
  int b = (w[0] > 0);
  for (int i = 1; i < int(w.size()); i++)
    b += kind(w[i]) == D;
  return b;
}
int dbmode = 0;
Mat matrix(Basis const &u, Basis const &v, Profile r) {
  Mat out(u.size());
  unordered_map<Word, int, Hash> ids;
  ids.reserve(v.size());
  for (int i = 0; i < int(v.size()); i++)
    ck(ids.emplace(v[i], i).second);
  Diagonal diag{r};
  for (int i = 0; i < int(u.size()); i++) {
    auto &col = out[i];
    auto cb = [&](const Word &w, int c) {
      if (dbmode && db(w) != db(u[i]))
        return;
      auto q = ids.find(w);
      if (q == ids.end()) {
        cerr << show(u[i]) << " -> " << show(w) << " " << c << endl;
        ck(false);
      }
      col.emplace_back(q->second, c);
    };
    diag(u[i], cb);
    combine(col);
  }
  return out;
}

#include "transfer.hpp"
