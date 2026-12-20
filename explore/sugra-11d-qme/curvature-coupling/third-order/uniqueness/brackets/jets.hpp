#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <thread>
#include <vector>
using namespace std;
using Bits = uint64_t;
constexpr int P = 251, N = 14;
int eps(int i, int j, int k, int l, int m) {
  int a[] = {i, j, k, l, m};
  int v = 1;
  for (int x = 0; x < 5; x++)
    for (int y = 0; y < x; y++) {
      if (a[x] == a[y])
        return 0;
      if (a[x] < a[y])
        v = -v;
    }
  return v;
}
struct Jet {
  int c, deriv[5], p,
      q; // derivative multiset, upper or first skew index, second skew
  int d() const { return c / 2 + 1; }
  bool X() const { return !(c & 1); }
  bool operator==(const Jet &a) const {
    return p == a.p && q == a.q && c == a.c &&
           equal(deriv, deriv + d(), a.deriv);
  }
  bool operator<(const Jet &a) const {
    if (c != a.c)
      return c < a.c;
    int i = 0;
    for (; i < d(); i++)
      if (deriv[i] != a.deriv[i])
        return deriv[i] < a.deriv[i];
    return p < a.p || (p == a.p && q < a.q);
  }
  string id() const {
    string s;
    s += '0' + c;
    for (int i = 0; i < d(); i++)
      s += '0' + deriv[i];
    s += '0' + p;
    if (!X())
      s += '0' + q;
    return s;
  }
};
Jet simple(int c, int i, int j) {
  Jet t{c, {}, j, -1};
  fill_n(t.deriv, t.d(), i);
  if (!t.X())
    t.p = i, t.q = j;
  return t;
}
using Jets = vector<Jet>;
int bino(int a, int b) {
  int r = 1;
  for (int i = 0; i < b; i++)
    r = r * (a - i) / (i + 1);
  return r;
}
// Build a normalized Taylor coefficient for a product. Derivative counts add.
pair<Jet, int> times(const Jet &a, const Jet &b, int diff, bool isX, int p,
                     int q = -1) {
  int cnt[5] = {}, other[5] = {}, v = 1, d = a.d() + b.d() - (diff >= 0);
  Jet r{2 * d - (isX ? 2 : 1), {}, p, q};
  assert(0 < d && d <= 5);
  for (int i = 0; i < a.d(); i++)
    cnt[a.deriv[i]]++;
  for (int i = 0; i < b.d(); i++)
    other[b.deriv[i]]++;
  if (diff >= 0 && --other[diff] < 0)
    return {r, 0};
  for (int i = 0, t = 0; i < 5; i++) {
    v *= bino(cnt[i] + other[i], cnt[i]);
    for (int j = 0; j < cnt[i] + other[i]; j++)
      r.deriv[t++] = i;
  }
  return {r, v};
}
struct Term {
  Jets js;
  int a, b, k; // paired marking (a,b), k integral coefficient
  string profile() const {
    string s;
    for (auto &j : js)
      s += '0' + j.c;
    sort(s.begin(), s.end());
    return s;
  }
};
struct Panel {
  vector<Term> terms;
  // input keeps odd order. All coefficients are polarized on distinct labels.
  void push(Jets js, int a, int b, int k) {
    if (!k)
      return;
    for (int j = 1; j < int(js.size()); j++)
      for (int l = j; l && js[l] < js[l - 1]; l--) {
        if (js[l].X() && js[l - 1].X())
          k = -k;
        swap(js[l], js[l - 1]);
      }
    for (int i = 1; i < int(js.size()); i++)
      if (js[i].X() && js[i] == js[i - 1])
        return;
    if (a > b)
      swap(a, b), k = -k;
    for (auto &t : terms)
      if (t.a == a && t.b == b && t.js == js) {
        t.k += k;
        return;
      }
    terms.push_back({js, a, b, k});
  }
  // Transpose of the constant-form derivation with a dual bivector mark.
  void D(const Jets &v) {
    int s = 1;
    for (int i = 0; i < int(v.size()); i++) {
      auto y = v[i];
      if (y.c == 1)
        continue;
      Jets w = v;
      Jet t = y;
      t.c--;
      if (y.X()) {
        int last = -1;
        for (int l = 0; l < y.d(); l++) {
          int p = y.deriv[l];
          if (p == last)
            continue;
          last = p;
          for (int j = 0; j < t.d(); j++)
            t.deriv[j] = y.deriv[j + (j >= l)];
          for (int q = 0; q < 5; q++)
            if (q != p && q != y.p) {
              t.p = p;
              t.q = q;
              w[i] = t;
              push(w, y.p, q, -s);
            }
        }
        s = -s;
      } else {
        for (int a = 0; a < 5; a++)
          for (int b = a + 1; b < 5; b++) {
            int j = 10 - a - b - y.p - y.q;
            int g = eps(j, a, b, y.p, y.q);
            if (g) {
              assert(0 <= j && j < 5);
              t.p = j;
              t.q = -1;
              w[i] = t;
              push(w, a, b, s * g);
            }
          }
      }
    }
  }
  // Polarize the two-letter terms, placing the fused test at the front.
  void Q(const Jets &v) {
    for (int i = 0; i < int(v.size()); i++)
      for (int j = i + 1; j < int(v.size()); j++) {
        auto x = v[i], y = v[j];
        int s = 1;
        Jets rest;
        for (int h = 0; h < int(v.size()); h++)
          if (h != i && h != j) {
            if (v[h].X() && ((x.X() && h < i) ^ (y.X() && h < j)))
              s = -s;
            rest.push_back(v[h]);
          }
        auto give = [&](const pair<Jet, int> &z, int k) {
          if (!k || !z.second)
            return;
          Jets w = rest;
          w.insert(w.begin(), z.first);
          push(w, -1, -1, k * s * z.second);
        };
        if (x.X() && y.X()) {
          give(times(x, y, x.p, true, y.p), -1);
          give(times(y, x, y.p, true, x.p), 1);
        } else if (!x.X() && !y.X()) {
          int k = 10 - x.p - x.q - y.p - y.q;
          int l = eps(k, x.p, x.q, y.p, y.q);
          if (l)
            give(times(x, y, -1, true, k), l);
        } else {
          if (!x.X())
            swap(x, y);
          give(times(x, y, x.p, false, y.p, y.q), -1);
          int u = x.p == y.p ? y.q : x.p == y.q ? y.p : -1;
          if (u >= 0)
            for (int h = 0; h < 5; h++)
              if (h != u) {
                give(times(y, x, h, false, h, u), x.p == y.p ? -1 : 1);
              }
        }
      }
  }
};
struct Slot {
  int c, d, up = -1, l[7] = {}; // first d sym, next two skew if form
  bool X() const { return !(c & 1); }
  int len() const { return d + (X() ? 0 : 2); }
};
struct Word {
  int n, vol, b;
  Slot slot[N];
  string profile() const {
    string s;
    for (int i = 0; i < n; i++)
      s += '0' + slot[i].c;
    sort(s.begin(), s.end());
    return s;
  }
  string code() const {
    string s;
    s += 'A' + b;
    s += 'A' + vol;
    for (int i = 0; i < n; i++) {
      auto &t = slot[i];
      s += '0' + t.c;
      if (t.X())
        s += 'A' + t.up;
      for (int l = 0; l < t.len(); l++)
        s += 'A' + t.l[l];
    }
    return s;
  }
  void check() const {
    assert(n > 0 && n < N && vol > 0 && vol <= 8 && (b == 0 || b == 1));
    int C[13] = {}, U[13] = {};
    int w = 0;
    if (b)
      U[vol] = U[vol + 1] = 1;
    for (int i = 0; i < n; i++) {
      auto &t = slot[i];
      assert(0 < t.c && t.c <= 8 && t.d == t.c / 2 + 1);
      w += t.c;
      if (t.X()) {
        assert(t.up >= vol + 2 * b && t.up < 12);
        U[t.up]++;
      }
      assert(t.len() <= 7);
      for (int j = 0; j < t.len(); j++) {
        assert(t.l[j] >= 0 && t.l[j] < 12);
        ++C[t.l[j]];
      }
    }
    assert(w + b == 15);
    for (int k = 0; k < 12; k++) {
      if (k < vol)
        assert(C[k] == 5);
      else
        assert(C[k] == U[k] && U[k] <= 1);
    }
  }
};
