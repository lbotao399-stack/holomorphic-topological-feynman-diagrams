#pragma once
#include <algorithm>
#include <cstdint>
#ifdef NDEBUG
#error "Assertions required"
#endif
#include <array>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
using V = vector<int>;
using Map = map<int, int>;
constexpr int p = 251;
int md(int x) {
  x %= p;
  return x < 0 ? x + p : x;
}
int inv(int x) {
  assert(x > 0 && x < p);
  static array<int, p> table{};
  if (!table[x]) {
    int a = 1;
    for (int i = 1; i <= p - 2; ++i)
      a = a * x % p;
    table[x] = a;
  }
  return table[x];
}
int sign(int i) { return i % 2 ? -1 : 1; }
template <class R, class T> void add(R &row, T const &x, int f) {
  if (!(f = md(f)))
    return;
  auto [it, ins] = row.try_emplace(x, f);
  if (!ins)
    if (!(it->second = (it->second + f) % p))
      row.erase(it);
}
template <class R> void sub(R &row, R const &z, int f) {
  if (!(f = md(f)))
    return;
  for (auto const &[x, c] : z)
    add(row, x, c * f);
}
struct B {
  int i = 0, a = 0, b = 0, c = 0;
  // i= mask of active polynomial powers 1,2. a,b powers in horizontal p, c
  // degree in first vertical variable.
  int k() const { return (i & 1) + (i >> 1); }
  int r() const { return a + b + i; }
  auto operator<=>(B const &) const = default;
};
using Form = map<B, int>;
int marked = 0;
struct W {
  int q = 0, t = 0, z = 0;
  array<int, 4> w{};
  array<int, 7> r{};
  B f;
  int v() const { return 28 + t + f.k() - marked; }
  int d() const { return v() - f.c; }
  int deg() const { return 5 + q + t + f.k(); }
  int balance() const {
    int x = f.r() + z + 3 * t;
    for (int j = 0; j < q; ++j)
      x += w[j];
    for (int j = 0; j < t; ++j)
      x += r[j];
    return x;
  }
  int next(int a) {
    int j = t;
    while (j && r[j - 1] > a)
      r[j] = r[j - 1], --j;
    if (j && r[j - 1] == a)
      return 0;
    r[j] = a;
    ++t;
    return sign(t - 1 - j);
  }
  int insertw(int a) {
    int j = q;
    while (j && w[j - 1] > a)
      w[j] = w[j - 1], --j;
    if (j && w[j - 1] == a)
      return 0;
    w[j] = a;
    ++q;
    return sign(j);
  }
  void rmw(int i) {
    for (int j = i + 1; j < q; ++j)
      w[j - 1] = w[j];
    w[--q] = 0;
  }
  void rmt(int i) {
    for (int j = i + 1; j < t; ++j)
      r[j - 1] = r[j];
    r[--t] = 0;
  }
  int mut(int i, int a) {
    int x = r[i] + a, sg = sign(t - i - 1);
    rmt(i);
    return next(x) * sg;
  }
  bool operator==(W const &) const = default;
  bool operator<(W const &y) const {
    if (t != y.t)
      return t < y.t;
    if (q != y.q)
      return q > y.q;
    if (f.r() != y.f.r())
      return f.r() < y.f.r();
    if (z != y.z)
      return z < y.z;
    if (w != y.w)
      return w < y.w;
    if (r != y.r)
      return r < y.r;
    return f < y.f;
  }
};
ostream &operator<<(ostream &o, W const &x) {
  o << "q" << x.q << "(";
  for (int i = 0; i < x.q; ++i)
    o << x.w[i] << ",";
  o << ") t" << x.t << "(";
  for (int i = 0; i < x.t; ++i)
    o << x.r[i] << ",";
  o << ") z" << x.z << " i" << x.f.i << " x" << x.f.a << "," << x.f.b << " y"
    << x.f.c << "," << x.d() << " b" << x.balance();
  return o;
}
struct WordHash {
  size_t operator()(W const &x) const {
    uint64_t a = x.q + x.t * 8 + x.z * 64 + x.f.a * 4096 + x.f.b * 262144 +
                 x.f.c * 16777216ULL + x.f.i * 1073741824ULL;
    for (int j = 0; j < x.t; ++j)
      a = 37 * a + x.r[j];
    for (int j = 0; j < x.q; ++j)
      a = 37 * a + x.w[j];
    a *= 11400714819323198485ULL;
    return a ^ (a >> 33);
  }
};
using Chain = unordered_map<W, int, WordHash>;
struct Koszul {
  // Active columns and rows are paired by increasing column order and greatest
  // pivot row.
  map<B, pair<Form, Form>> piv;
  set<B> cols;
  vector<B> hom;
  Koszul(int t, int l) {
    int u = 28 + t - marked;
    vector<B> all;
    for (int i = 0; i <= 3; ++i)
      for (int a = 0; a + i <= l; ++a) {
        B x{i, a, l - i - a, 0};
        for (int c = 0; c <= u + x.k(); ++c) {
          x.c = c;
          all.push_back(x);
          Form row, pr = {{x, 1}};
          for (int j = 1; j <= 2; ++j)
            if (i & j) {
              int s = sign(j == 2 && (i & 1));
              if (c)
                add(row, B{i - j, a + j, x.b, c - 1}, s * c);
              if (u + x.k() - c)
                add(row, B{i - j, a, x.b + j, c}, s * (u + x.k() - c));
            }
          while (!row.empty()) {
            auto [key, f] = *row.rbegin();
            auto it = piv.find(key);
            if (it == piv.end()) {
              // retain reduced pivot row, recursively track normalized
              // preimages
              cols.insert(x);
              int unit = inv(f);
              for (auto &[a, b] : row)
                b = b * unit % p;
              for (auto &[a, b] : pr)
                b = b * unit % p;
              piv[key] = {pr, row};
              break;
            }
            int mul = md(-f * inv(it->second.second.rbegin()->second));
            sub(row, it->second.second, mul);
            sub(pr, it->second.first, mul);
          }
        }
      }
    for (auto x : all) {
      assert(!cols.count(x) || !piv.count(x));
      if (!cols.count(x) && !piv.count(x))
        hom.push_back(x);
    }
  }
  void reduce(Form &row, Form &prim) {
    Form residual;
    while (!row.empty()) {
      auto [key, f] = *row.rbegin();
      auto it = piv.find(key);
      if (it == piv.end()) {
        residual[key] = f;
        row.erase(key);
        continue;
      }
      sub(row, it->second.second, -f);
      sub(prim, it->second.first, f);
    }
    row.swap(residual);
  }
};
Koszul &ker(int t, int l) {
  static map<pair<int, int>, Koszul> ks;
  return ks.try_emplace({t + 10 * marked, l}, t, l).first->second;
}
void insertA(Chain &out, W x, int j, int coeff) {
  // sort A_j first into existing A letters, after any W letters
  if (!md(coeff) || !j)
    return;
  if (j < 3) {
    if (x.f.i & j)
      return;
    coeff *= sign(j == 2 && (x.f.i & 1));
    x.f.i += j;
    add(out, x, coeff);
    return;
  }
  // polynomial division by v(v-x1)(v-x2). Complete symmetric polynomials in
  // x1,x2.
  for (int i = 0; i <= j - 3; ++i)
    for (int l = 0; l <= j - 3 - i; ++l) {
      W y = x;
      y.f.a += i;
      y.f.b += l;
      int f = y.next(j - 3 - i - l);
      if (f)
        add(out, y, coeff * f * sign(x.t + x.f.k()));
    }
  for (int i = 0; i <= j - 2; ++i) {
    W y = x;
    y.f.a += i;
    y.f.b += j - 2 - i;
    insertA(out, y, 2, coeff);
    if (i) {
      y.f.b++;
      insertA(out, y, 1, -coeff);
    }
  }
}
void dw(Chain &out, W const &x, int coeff, bool mark) {
  for (int i = 0; i < x.q; ++i) {
    int j = x.w[i], c = coeff * sign(i);
    W z = x;
    z.rmw(i);
    for (int k = i + 1; k < x.q; ++k) {
      W y = z;
      y.rmw(k - 1);
      int f = y.insertw(j + x.w[k]);
      if (f)
        add(out, y, c * sign(k + 1) * (x.w[k] - j) * f);
    }
    for (int h = 1; h <= 2; ++h)
      if (x.f.i & h) {
        W y = z;
        y.f.i -= h;
        insertA(out, y, h + j, c * (h + j + 1) * sign(h == 2 && (x.f.i & 1)));
      }
    W y = z;
    y.f.a += j;
    add(out, y, c * (x.f.a - (j + 1) * (x.f.c + 2) + x.t));
    y = z;
    y.f.b += j;
    add(out, y, c * (x.f.b - (j + 1) * (x.d() + 2) + x.t));
    if (mark) {
      y = z;
      y.z += j;
      add(out, y, c * (x.z - 2 * (j + 1)));
    }
    for (int h = 0; h < x.t; ++h) {
      y = z;
      int f = y.mut(h, j);
      if (f)
        add(out, y, f * c * (x.r[h] + j + 4));
      for (int k = 1; k < j; ++k) {
        y = z;
        f = y.mut(h, j - k);
        if (!f)
          continue;
        y.f.a += k;
        add(out, y, f * c);
        y.f.a -= k;
        y.f.b += k;
        add(out, y, f * c);
      }
    }
  }
}
void da(Chain &out, W const &x, int coeff) {
  for (int j = 1; j <= 2; ++j)
    if (x.f.i & j) {
      int s = coeff * sign(x.q + (j == 2 && (x.f.i & 1)));
      W y = x;
      y.f.i -= j;
      if (x.f.c) {
        --y.f.c;
        y.f.a += j;
        add(out, y, s * x.f.c);
        y.f.c++;
        y.f.a -= j;
      }
      if (x.d()) {
        y.f.b += j;
        add(out, y, s * x.d());
      }
    }
}
Chain boundary(Chain const &x, bool mark) {
  Chain y;
  for (auto const &[v, c] : x) {
    da(y, v, c);
    dw(y, v, c, mark);
  }
  return y;
}
void enumeratePos(W x, int d, int slots, int tail, int low, int h, bool mark,
                  vector<W> &basis) {
  if (d < 0)
    return;
  if (slots) {
    for (int j = low; j <= d; ++j) {
      W y = x;
      y.w[y.q++] = j;
      enumeratePos(y, d - j, slots - 1, tail, slots == 1 ? 0 : j + 1, h, mark,
                   basis);
    }
  } else if (tail) {
    for (int j = low; j <= d; ++j) {
      W y = x;
      y.r[y.t++] = j;
      enumeratePos(y, d - j, 0, tail - 1, j + 1, h, mark, basis);
    }
  } else {
    for (int z = 0; z <= (mark ? d : 0); ++z) {
      x.z = z;
      for (auto b : ker(x.t, d - z).hom)
        if (b.k() == h) {
          x.f = b;
          basis.push_back(x);
        }
    }
  }
}
vector<W> harmonic(int deg, int mint, bool mark) {
  vector<W> basis;
  for (int t = mint; t <= 6; ++t)
    for (int h = 0; h <= 1; ++h) {
      int q = deg - 5 - t - mark - h;
      if (q < 0)
        continue;
      enumeratePos({}, 34 + mark - 3 * t, q, t, q ? 1 : 0, h, mark, basis);
    }
  sort(basis.begin(), basis.end());
  return basis;
}
Chain simplify(Chain row, bool mark, Chain *lift = nullptr) {
  Chain keep;
  vector<pair<W, int>> flat;
  while (!row.empty()) {
    flat.assign(row.begin(), row.end());
    row.clear();
    sort(flat.begin(), flat.end(),
         [](auto const &a, auto const &b) { return a.first < b.first; });
    for (auto it = flat.begin(); it != flat.end();) {
      auto x = it->first;
      W tt = x;
      tt.f = {};
      int l = x.f.r();
      Form t;
      do {
        t.emplace_hint(t.end(), it->first.f, it->second);
        ++it;
        if (it == flat.end())
          break;
        auto const &v = it->first;
        if (v.t != x.t || v.q != x.q || v.f.r() != l || v.z != x.z ||
            v.w != x.w || v.r != x.r)
          break;
      } while (true);
      auto &k = ker(x.t, l);
      Form prim;
      k.reduce(t, prim);
      for (auto [j, c] : t)
        if (!k.cols.count(j)) {
          tt.f = j;
          add(keep, tt, c);
        }
      for (auto [j, c] : prim) {
        tt.f = j;
        c *= sign(x.q + 1);
        dw(row, tt, c, mark);
        if (lift)
          add(*lift, tt, c);
      }
    }
  }
  return keep;
}
Chain transfer(W const &x, bool mark, Chain *lift = nullptr) {
  Chain raw;
  dw(raw, x, 1, mark);
  da(raw, x, 1);
  if (lift)
    add(*lift, x, 1);
  return simplify(std::move(raw), mark, lift);
}
