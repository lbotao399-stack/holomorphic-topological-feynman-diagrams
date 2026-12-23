#pragma once
const int VSIGN = -1;
void inc(Poly &out, int64_t scale, Poly const &y, Id h = 0, Id extra = 0) {
  int c = md(scale);
  if (!c)
    return;
  for (auto const &[w, d] : y) {
    if (!d)
      continue;
    Word u = w;
    if (h)
      u.insert(lower_bound(u.begin(), u.end(), h), h);
    if (extra)
      u.insert(lower_bound(u.begin(), u.end(), extra), extra);
    put(out, u, c * d);
  }
}
void pairput(Poly &out, int64_t scale, Poly const &f, Poly const &g, Id h = 0) {
  int c = md(scale);
  if (!c || f.empty() || g.empty())
    return;
  for (auto const &[w, d] : f)
    if (d)
      for (auto const &[u, m] : g)
        if (m && w[0] != u[0]) {
          Word v = w + u;
          sort(v.begin(), v.end());
          if (h)
            v.insert(lower_bound(v.begin(), v.end(), h), h);
          put(out, v, c * d * m * (w[0] < u[0] ? 1 : -1));
        }
}
map<array<int, 5>, Poly> Jspace;
Poly const &vspatial(int n, int t, int k, int p, int s) {
  auto key = array<int, 5>{n, t, k, p, s};
  if (auto f = Jspace.find(key); f != Jspace.end())
    return f->second;
  auto &o = Jspace[key];
  if (!s)
    return o;
  int i = s - (t != Y), div = t == Y ? 1 : invs[s];
  int m = t == A ? k + 1 : t == D ? md((2 * k + 3) * invs[2]) : 1;
  for (int a = 0; a <= p; a++)
    for (int b = 1; b <= i + 1; b++)
      inc(o, 1LL * m * div * b, vspatial(n, t == A ? A : D, k + (t != Y), p - a, i + 1 - b),
          code(Y, a, b));
  if (t == A && n)
    inc(o, -div * (p + 1), vspatial(n - 1, D, k, p + 1, i));
  if (t == D)
    inc(o, -div * invs[2] * (p + 1), vspatial(n, A, k + 1, p + 1, i));
  if (t == Y)
    inc(o, -(p + 1), vspatial(n, A, 0, p + 1, i));
  int coef = t == A   ? (k + 1) * (2 * k + 3) * (k + 2)
             : t == D ? md((2 * k + 3) * (k + 2) * (2 * k + 5) * invs[2])
                      : 3;
  for (int a = 0; a <= p; a++)
    for (int b = 0; b <= i; b++) {
      int c = md(1LL * div * coef * (b + 3) * (b + 2) * (b + 1));
      inc(o, c, spatial(n, t == A ? A : D, t == Y ? 1 : k + 2, p - a, i - b),
          code(Y, a, b + 3));
    }
  return o;
}
enum { ZZ, YY, XX, LM };
struct Deltas {
  int z = 0, y = 0, x = 0, q = 0;
};
Deltas operator+(Deltas a, Deltas b) { return {a.z + b.z, a.y + b.y, a.x + b.x, a.q + b.q}; }
int rising_int(int i, int k) {
  int a = 1;
  for (int j = 1; j <= k; j++)
    a = md(a * (i + j));
  return a;
}
int pow2(int n) {
  int a = 1;
  for (int j = 0; j < n; j++)
    a = md(a * 2);
  return a;
}
map<array<int, 6>, Poly> fieldcache;
Poly const &field(int t, int p, int E, int m, int y, int zq) {
  auto key = array<int, 6>{t, p, E, m, y, zq};
  if (auto it = fieldcache.find(key); it != fieldcache.end())
    return it->second;
  auto &o = fieldcache[key];
  int r = m / 2;
  auto mon = [&](int s, int d, int c, int kq, int a, int dz = 0) {
    if (E < s || m < d || (E - s) % 2 || (m - d) % 2)
      return;
    int k = (E - s) / 2, v = kq + zq;
    int f = md(1LL * c * rising_int(k, v) * inv(pow2(k)) * rising_int(p, dz));
    inc(o, f, spatial((m - d) / 2, a, k + v, p + dz, y));
  };
  if (t == ZZ) {
    mon(0, 0, 1, 1, A);
    mon(1, 1, 1, 1, D);
  }
  if (t == YY)
    mon(0, 0, -1, 0, D);
  if (t == XX)
    mon(0, 1, -1, 0, D, 1);
  if ((t == XX || t == LM) && !(m % 2)) {
    int s = (t == XX);
    if (E >= s && (E - s) % 2 == 0) {
      int k = (E - s) / 2, c = md(rising_int(k, zq) * inv(pow2(k))), j = k + zq;
      inc(o, c * (y + 1), spatial(r, D, j, p, y + 1));
      for (int a = 0; a <= p; a++)
        for (int b = 0; b <= y; b++)
          inc(o, -c * (j + 1) * (b + 1), spatial(r, D, j + 1, p - a, y - b), code(Y, a, b + 1));
    }
  }
  return o;
}
map<array<int, 4>, Poly> Vcache;
Poly const &vfield(int h, int p, int E, int m) {
  auto key = array<int, 4>{h, p, E, m};
  if (auto f = Vcache.find(key); f != Vcache.end())
    return f->second;
  auto &o = Vcache[key];
  if (E < 0 || m < 0)
    return o;
  Deltas tz{1}, ty{0, 1}, tx{0, 0, 1}, tq{0, 0, 0, 1};
  auto add = [&](int a, Deltas l, Deltas r, int mul, bool H) {
    int s = H ? p : 0;
    for (int v = 0; v <= s; v++)
      for (int i = 0; i <= p - v; i++)
        for (int b = 0; b <= m; b++)
          for (int j = 0; j <= E; j++) {
            auto const &f = field(a, i + l.z, j + l.x, b, l.y, l.q);
            if (f.empty())
              continue;
            auto const &g = field(h, p - v - i + r.z, E - j + r.x, m - b, r.y, r.q);
            if (g.empty())
              continue;
            int left = md(1LL * rising_int(i, l.z) * rising_int(j, l.x) * fact(l.y));
            int right =
                md(1LL * rising_int(p - v - i, r.z) * rising_int(E - j, r.x) * fact(r.y));
            pairput(o, 1LL * VSIGN * mul * (H ? 2 : 1) * left * right, f, g,
                    H ? code(Y, v, 2) : 0);
          }
  };
  for (int t : {XX, YY, ZZ}) {
    Deltas d = t == XX ? tx : t == YY ? ty : tz;
    add(t, tx + tx, tq + d, 2, true);
    add(t, tq, tx + tx + d, 2, true);
    add(t, tq, tq + d, 2, true);
    add(t, tx + tx, ty + ty + d, 1, false);
    add(t, tq, ty + ty + d, 2, false);
    add(t, ty + ty, tx + tx + d, 1, false);
    add(t, ty + ty, tq + d, 2, false);
    add(t, tx + ty, tx + ty + d, -2, false);
  }
  add(LM, tx, tx + tq, -4, true);
  add(LM, ty, ty + tq, -4, false);
  return o;
}
map<array<int, 3>, Change> JC;
Change const &jterm(Id g, int n, int mode) {
  auto key = array<int, 3>{g, n, mode};
  if (auto it = JC.find(key); it != JC.end())
    return it->second;
  auto &out = JC[key];
  int t = kind(g), p = iv(g), k = iw(g);
  Poly a;
  if (t == Y)
    inc(a, 1, vspatial(n, Y, 0, p, k));
  else {
    int w = t == A ? pow2(k) : md(-invs[2 * k + 1] * pow2(k));
    int E = 2 * k + (t == A), m = 2 * n - (t == A);
    inc(a, w, vfield(ZZ, p, E - 1, m + 1));
    inc(a, -w, vfield(YY, p, E, m));
    auto put2 = [&](Id u, Id v, Id h, int64_t c) {
      if (u == v)
        return;
      Word z{u, v, h};
      if (v < u) {
        swap(z[0], z[1]);
        c = -c;
      }
      put(a, z, md(c));
    };
    if (!n)
      for (int v = 0; v <= p; v++)
        for (int b = 0; b <= p - v; b++)
          for (int j = 1; j <= k + 1; j++) {
            int i = k + 1 - j;
            Id h = code(Y, p - v - b, 3);
            int c = 6 * (j + 1) * (2 * j + 3);
            if (t == A) {
              put2(code(A, v, i), code(D, b, j + 1), h, -i * c);
              put2(code(D, v, i), code(A, b, j + 1), h, -j * c);
            } else {
              int d = md(i * (2 * i - 1) + (2 * k + 1) * invs[2] + j * (2 * j - 1));
              put2(code(D, v, i), code(D, b, j + 1), h, -1LL * d * invs[2 * k + 1] * c);
            }
          }
  }
  for (auto const &[z, c] : a)
    if (c && !binary_search(z.begin(), z.end(), B)) {
      if (z[0] == X) {
        cerr << "translation X " << int(g) << endl;
        ck(false);
      }
      if (auto it = find(z.begin(), z.end(), J); it != z.end()) {
        if (t == Y) {
          cerr << "translation Y " << int(g) << endl;
          ck(false);
        }
        if (mode) {
          auto u = z;
          u.erase(it - z.begin(), 1);
          out.push_back({u, md((it - z.begin()) % 2 ? c : -c)});
        }
      } else if (!mode)
        out.push_back({z, c});
    }
  return out;
}
template <class Fn> void japply(Word const &w, int n, int mode, Fn f) {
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
    auto const &terms = jterm(g, n, mode);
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
template <class Fn> void jrotation(Word const &w, bool source, bool y, int n, Fn f) {
  auto pref = [&](Word const &u, Id g, int mode, int c, bool yy) {
    for (auto const &[seq, m] : jterm(g, n, mode)) {
      auto z = u;
      int val = mergec(z, seq, md(c) * m);
      if (val)
        f(z, yy, md(val));
    }
  };
  if (!source) {
    ck(w[0] > 1);
    if (binary_search(w.begin() + 1, w.end(), L))
      return;
    ck(y);
    auto u = w;
    u[0]--;
    u.erase(lower_bound(u.begin() + 1, u.end(), U));
    int div = invs[2 * w[0] - 2];
    japply(u, n, 1, [&](Word const &z, int c) { f(z, true, md(c * div)); });
    japply(u, n, 0, [&](Word const &z, int c) { f(z, false, md(-c * div)); });
    u[0]++;
    pref(u, F, 0, invs[2], false);
  } else if (w[0]) {
    japply(w, n, 0, [&](Word const &z, int c) { f(z, true, c); });
    auto z = w;
    z[0]++;
    pref(z, F, 0, -int(w[0]), true);
    pref(w, J, 1, 1, true);
    pref(w, J, 0, -1, false);
  } else {
    japply(w, n, 0, [&](Word z, int c) {
      z[0] = 1;
      append(z, L);
      f(z, false, md(-c));
    });
    japply(w, n, 1, [&](Word z, int c) {
      z[0] = 1;
      append(z, L);
      f(z, true, c);
    });
    Apply(w, 1, 0, true, [&](Word z, int c) {
      z[0] = 1;
      pref(z, F, 0, c, false);
    });
  }
}
