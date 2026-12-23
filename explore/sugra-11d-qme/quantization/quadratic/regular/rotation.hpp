#pragma once
// Series in U = beta dot beta.  Tensors use ordinary Taylor coefficients.
int radial_height = 0;
map<array<int, 5>, Poly> spatial_cache;
Poly const &spatial(int n, int t, int k, int p, int s) {
  ck(k >= 0 && p >= 0 && s >= 0 && n >= 0);
  array<int, 5> key = {n, t, k, p, s};
  if (auto it = spatial_cache.find(key); it != spatial_cache.end())
    return it->second;
  auto &o = spatial_cache[key];
  if (!s) {
    if (!n && t == A && k > 0)
      put(o, Word(1, code(A, p, k - 1)), invs[k]);
    if (!n && t == D)
      put(o, Word(1, code(D, p, k)), -1);
    return o;
  }
  auto add = [&](int c, Poly const &y, Id h = 0) {
    c = md(c);
    for (auto const &[w, d] : y) {
      auto u = w;
      if (h)
        u.insert(lower_bound(u.begin(), u.end(), h), h);
      put(o, u, c * d);
    }
  };
  int i = s - (t != Y), div = t == Y ? 1 : invs[s];
  int m = t == A ? k + 1 : t == D ? md((2 * k + 3) * invs[2]) : 1;
  for (int a = 0; a <= p; a++)
    for (int b = 1; b <= i + 1; b++) {
      int term = md(1LL * m * div * b);
      add(term, spatial(n, t == A ? A : D, k + (t != Y), p - a, i + 1 - b), code(Y, a, b));
    }
  if (t == A && n)
    add(-div * (p + 1), spatial(n - 1, D, k, p + 1, i));
  if (t == D)
    add(-div * invs[2] * (p + 1), spatial(n, A, k + 1, p + 1, i));
  if (t == Y)
    add(-(p + 1), spatial(n, A, 0, p + 1, i));
  return o;
}
map<array<int, 3>, Change> RC;
Change const &rotterm(Id g, int n, int mode) {
  auto key = array<int, 3>{g, n, mode};
  if (auto it = RC.find(key); it != RC.end())
    return it->second;
  int t = kind(g), p = iv(g), q = iw(g);
  auto &out = RC[key];
  if (t == Y && !mode) {
    if (q >= 2 * n - 1)
      for (auto const &[w, c] : spatial(n, Y, 0, p, q)) {
        if (!c || w[0] == B)
          continue;
        ck(w[0] != X && w[0] != J);
        out.push_back({w, c});
      }
  }
  if (t == A && n == 1) {
    if (mode)
      out.push_back({Word(1, code(D, p + 1, q + 1)), md((p + 1) * (q + 1))});
    else
      for (int i = 0; i <= p + 1; i++)
        for (int r = 0; r <= q + 1; r++) {
          int j = p + 1 - i, b = q + 1 - r;
          Id u = code(D, i, r), v = code(D, j, b);
          if (u >= v || u == J)
            continue;
          int c = md((q + 1) * (i * (2 * b + 1) - j * (2 * r + 1)));
          if (c)
            out.push_back({Word{u, v}, c});
        }
  }
  return out;
}
template <class Fn> void rotate_apply(Word const &w, int n, int mode, Fn f) {
  int sign = 1;
  for (int i = 1; i < int(w.size()); i++) {
    Id g = w[i];
    bool vec = kind(g) != Y;
    if (i > 1 && !vec && w[i - 1] == g)
      continue;
    int cnt = 1;
    if (!vec)
      while (i + cnt < int(w.size()) && w[i + cnt] == g)
        cnt++;
    auto const &terms = rotterm(g, n, mode);
    if (!terms.empty()) {
      Word base = w;
      base.erase(i, 1);
      for (auto const &[seq, c] : terms) {
        Word z = base;
        int val = mergec(z, seq, c * cnt * (vec ? sign : 1));
        if (val)
          f(z, md(val));
      }
    }
    if (vec)
      sign = -sign;
  }
}
template <class Fn> void rotation(Word const &w, bool source, bool y, int n, Fn f) {
  Id R = code(D, 2, 0);
  if (!source) {
    ck(w[0] > 1);
    if (binary_search(w.begin() + 1, w.end(), L))
      return;
    ck(y);
    auto u = w;
    u[0]--;
    u.erase(lower_bound(u.begin() + 1, u.end(), U));
    int div = invs[2 * w[0] - 2];
    rotate_apply(u, n, 1, [&](Word const &z, int c) { f(z, true, md(c * div)); });
    rotate_apply(u, n, 0, [&](Word const &z, int c) { f(z, false, md(-c * div)); });
  } else if (w[0]) {
    rotate_apply(w, n, 0, [&](Word const &z, int c) { f(z, true, c); });
    if (n == 1) {
      auto z = w;
      z[0]++;
      int s = addext(z, R);
      if (s)
        f(z, true, md(2 * s * w[0]));
    }
  } else {
    rotate_apply(w, n, 0, [&](Word z, int c) {
      z[0] = 1;
      append(z, L);
      f(z, false, md(-c));
    });
    rotate_apply(w, n, 1, [&](Word z, int c) {
      z[0] = 1;
      append(z, L);
      f(z, true, c);
    });
    if (n == 1) {
      Apply(w, 1, 0, true, [&](Word z, int c) {
        z[0] = 1;
        int s = addext(z, R);
        if (s)
          f(z, false, md(-2 * s * c));
      });
    }
  }
}
