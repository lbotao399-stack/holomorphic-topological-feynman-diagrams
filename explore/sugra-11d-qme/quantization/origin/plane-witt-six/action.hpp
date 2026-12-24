#include "eliminate.hpp"
struct init_binom {
  int t[85][85] = {}, a[251] = {};
  init_binom() {
    for (int i = 0; i < 85; ++i) {
      t[i][0] = 1;
      for (int j = 1; j <= i; ++j)
        t[i][j] = md(t[i - 1][j] + t[i - 1][j - 1]);
    }
    for (int i = 1; i < 251; ++i)
      a[i] = inv(i);
  }
} maths;
int bnm(int n, int k) { return maths.t[n][k] * sign(n - k); }
W sw(W x) {
  x.f.c = x.d();
  swap(x.f.a, x.f.b);
  return x;
}
Chain swap12(Chain const &in) {
  Chain out;
  for (auto const &[v, c] : in)
    add(out, sw(v), c);
  return out;
}
Chain wedgeShift(W const &v) {
  // Expand the marked horizontal factors around an unshifted reference X.
  // f.a becomes the exponent of X, f.c that of its vertical coordinate.
  Chain cur = {{W(), 1}};
  for (int i = 0; i < v.t; ++i) {
    Chain n;
    for (auto const &[x, c] : cur)
      for (int j = 0; j <= v.r[i]; ++j) {
        W y = x;
        y.f.a += v.r[i] - j;
        int f = y.next(j);
        if (f)
          add(n, y, c * f * bnm(v.r[i], j));
      }
    cur.swap(n);
  }
  assert(v.q + v.f.k() <= 1);
  Chain out;
  for (auto const &[x, c] : cur) {
    if (v.q) {
      int h = v.w[0] + 1;
      for (int j = 2; j <= h; ++j) {
        W y = x;
        y.f.a += h - j;
        y.insertw(j - 1);
        add(out, y, c * bnm(h, j));
      }
      for (int j = 1; j <= h - 1; ++j) {
        W y = x;
        y.f.a += h - 1 - j;
        y.f.c = 1;
        y.f.i = j;
        add(out, y, c * h * bnm(h - 1, j));
      }
    } else if (v.f.i) {
      for (int j = 1; j <= v.f.i; ++j) {
        W y = x;
        y.f.a += v.f.i - j;
        y.f.i = j;
        add(out, y, c * bnm(v.f.i, j));
      }
    } else
      add(out, x, c);
  }
  return out;
}
Chain const &shifted(W x) {
  static map<W, Chain> cache;
  x.f.a = x.f.b = x.f.c = x.z = 0;
  auto [it, added] = cache.try_emplace(x);
  if (added)
    it->second = wedgeShift(x);
  return it->second;
}
Chain rotate(Chain const &in) {
  // old 0,1,2 = new 2,0,1, using new position 0 as anchor
  Chain out;
  for (auto const &[x, c] : in)
    for (auto const &[v, k] : shifted(x)) {
      int z = md(c * k);
      for (int a = 0; a <= x.f.b; ++a)
        for (int u = 0; u <= x.d(); ++u)
          for (int j = 0; j <= x.z; ++j) {
            W y = v;
            y.z = j;
            y.f.a = a;
            y.f.b = v.f.a + x.f.a + x.f.b - a + x.z - j;
            y.f.c = u;
            int f =
                md(md(z * bnm(x.f.b, a)) * bnm(x.d(), u)) * sign(x.f.a + x.f.c);
            f = md(f * bnm(x.z, j));
            int i = v.f.i;
            y.f.i = 0;
            if (i)
              insertA(out, y, i, f);
            else
              add(out, y, f);
          }
    }
  return out;
}
Chain alt(Chain const &in) {
  Chain temp = in;
  sub(temp, swap12(in), -1);
  Chain out = rotate(temp);
  sub(out, in, 1);
  sub(out, swap12(out), -1);
  return out;
}
// Tail change P_old(s)=G(s)(s-B) to P_new(s)=G(s)(s-Z).
// The key has a=power Z, b=power B, i=number of remainders G (at most one).
Chain const &change(W orig, bool vanish) {
  static map<W, Chain> cache;
  W key;
  key.t = orig.t;
  key.r = orig.r;
  key.z = vanish;
  auto [it, fresh] = cache.try_emplace(key);
  if (fresh) {
    Chain cur = {{W(), 1}};
    for (int h = 0; h < orig.t; ++h) {
      Chain nx;
      int j = orig.r[h];
      for (auto const &[x, c] : cur) {
        auto emit = [&](int s, int z, int b, int f) {
          if (vanish && z)
            return;
          W y = x;
          y.f.a += z;
          y.f.b += b;
          if (s < 0) {
            if (y.f.i)
              return;
            y.f.i = 1;
            f *= sign(y.t);
          } else
            f *= y.next(s);
          if (f)
            add(nx, y, c * f);
        };
        emit(j, 0, 0, 1);
        for (int k = 0; k < j; ++k) {
          emit(j - 1 - k, k + 1, 0, 1);
          emit(j - 1 - k, k, 1, -1);
        }
        emit(-1, j + 1, 0, 1);
        emit(-1, j, 1, -1);
      }
      cur.swap(nx);
    }
    it->second = std::move(cur);
  }
  return it->second;
}
void finish(Chain &out, W const &v, W const &tail, int a, int b, int c, int mul,
            bool anchor, int insertion = 0, bool active = false) {
  if (!md(mul))
    return;
  W y = v;
  y.f = {0, a, b, c};
  y.z = 0;
  y.t = tail.t;
  y.r = tail.r;
  if (insertion) {
    if (insertion <= 1)
      return;
    mul *= y.insertw(insertion - 1);
    if (!mul)
      return;
  }
  auto save = [&](W x, int f) {
    assert(x.f.a >= 0 && x.f.b >= 0);
    if ((!insertion || active) && v.f.i)
      insertA(out, x, v.f.i, f);
    else
      add(out, x, f);
  };
  if (!tail.f.i)
    save(y, mul);
  else {
    y.f.i = 2;
    save(y, mul);
    y.f.i = 1;
    ++y.f.a;
    save(y, -mul);
    if (anchor) {
      --y.f.a;
      ++y.f.b;
      save(y, -mul);
    }
  }
}
int tt(int i, int j) {
  int n = i + j;
  return md(md((n + 2) * (n + 3) * maths.a[i + 1]) * maths.a[j + 1]) *
         maths.a[i + 2] % p;
}
void fixedref(Chain &direct, Chain &alt2, W x, int v) {
  int a = x.f.a, b = x.f.b, c = x.f.c, d = x.d(), z = x.z, t = x.t;
  int total = t + x.f.k();
  // [A, mark]
  if (x.f.i && x.f.i + z >= 2) {
    W y = x;
    y.z = 0;
    y.f.i = 0;
    int sg = y.insertw(x.f.i + z - 1);
    add(direct, y, sg * sign(total + 1) * v);
  }
  for (int i = 0; i < t; ++i) {
    W y = x;
    y.z = 0;
    y.rmt(i);
    int cc = v * sign(i + x.f.k() + total + 1);
    for (int da = 0; da < 2; ++da)
      for (int db = 0; db < 2; ++db) {
        int j = z + x.r[i] + 2 - da - db;
        if (j < 1)
          continue;
        W u = y;
        u.f.a += da;
        u.f.b += db;
        int sg = u.insertw(j);
        add(direct, u, cc * sg * sign(da + db));
      }
  }
  for (auto const &[h, f] : change(x, false)) {
    int k = md(f * v), Z = h.f.a, B = h.f.b;
    // [A, T2] with old T0 as reference.
    if (!d && x.f.i)
      finish(alt2, x, h, a, z + Z, c, k * sign(total), false, x.f.i + b + B);
    // [T2,mark]
    int sc = md(k * sign(total + x.q) * tt(d, 0));
    finish(alt2, x, h, a, b + z + B + Z - 1, c,
           sc * (b + B - md((d + 2) * maths.a[2]) * z), false);
    // [T1,T2]
    sc = md(k * sign(total + x.q + 1) * maths.a[2]);
    finish(alt2, x, h, a + b + B - 1, z + Z, c + d + 1,
           sc * ((a + B) * tt(c, d) - (b + B) * tt(d, c)), false);
  }
}
int vweight(int a, int b, int r) {
  static int cache[40][40][40] = {};
  int &z = cache[a][b][r];
  if (!z) {
    int s = 0;
    for (int i = max(0, r - b); i <= min(r, a); ++i)
      s = md(s + bnm(a, i) * bnm(b, r - i) * tt(i, r - i));
    z = 1 + s;
  }
  return z - 1;
}
void atmark(Chain &direct, Chain &alt2, Chain const &in) {
  Chain moved, at, tt0, tt1;
  for (auto const &[x, coef] : in)
    for (auto const &[v, f] : shifted(x)) {
      W h = v;
      h.z = (v.f.a + x.z) * 2 + v.f.c;
      h.f.a = x.f.a;
      h.f.b = x.f.b;
      h.f.c = x.f.c;
      add(moved, h, f * coef * sign(x.z));
    }
  for (auto const &[x, k] : moved) {
    int a = x.f.a, b = x.f.b, c = x.f.c, dy = x.z % 2, A = x.z / 2;
    int d = 27 + x.t + (x.f.i ? 1 : 0) - dy - c;
    assert(d >= 0);
    for (int r = 0; r <= c; ++r) {
      W v = x;
      v.f.c = c + d - r + dy;
      int l = md(k * bnm(c, r)) * sign(d);
      for (int i = 0; i <= a; ++i)
        for (int j = 0; j <= b; ++j) {
          v.f.a = A + a + b - i - j;
          v.f.b = i;
          v.z = j;
          add(at, v, l * bnm(a, i) * bnm(b, j));
        }
    }
    int l = md(k * sign(x.t + x.q + (x.f.i ? 1 : 0) + 1) * maths.a[2]);
    for (int r = 0; r <= c + d; ++r) {
      int u = vweight(c, d, r), w = vweight(d, c, r);
      int m = md(l * (a * u - b * w));
      int n = md(l * (u - w));
      W v = x;
      v.f.c = c + d + dy - r;
      v.z = 0;
      if (m)
        for (int i = 0; i < a + b; ++i) {
          v.f.a = A + a + b - 1 - i;
          v.f.b = i;
          add(tt0, v, m * bnm(a + b - 1, i));
        }
      if (n)
        for (int i = 0; i <= a + b; ++i) {
          v.f.a = A + a + b - i;
          v.f.b = i;
          add(tt1, v, n * bnm(a + b, i));
        }
    }
  }
  for (auto const &[v, coef] : at) {
    int a = v.f.a, b = v.f.b, c = v.f.c, z = v.z;
    if (v.t && v.r[0] == 0) {
      W rest = v;
      rest.rmt(0);
      for (auto const &[h, g] : change(rest, true))
        finish(direct, v, h, a + 1, b + 1, c, g * coef * sign(v.t), true,
               1 + z + h.f.b, true);
    }
    if (v.f.i)
      for (auto const &[h, g] : change(v, true))
        finish(direct, v, h, a, b, c, g * coef * sign(v.t + 1), true,
               v.f.i + z + h.f.b);
  }
  for (auto const &[v, coef] : tt0)
    for (auto const &[h, g] : change(v, true))
      finish(alt2, v, h, v.f.a, v.f.b + h.f.b, v.f.c, coef * g, true);
  for (auto const &[v, coef] : tt1)
    for (auto const &[h, g] : change(v, true))
      if (h.f.b)
        finish(alt2, v, h, v.f.a, v.f.b + h.f.b - 1, v.f.c,
               md(coef * g * h.f.b), true);
}
Chain J(Chain const &in) {
  Chain out, a;
  assert(marked);
  for (auto const &[x, v] : in)
    fixedref(out, a, x, v);
  atmark(out, a, in);
  marked = 0;
  sub(out, a, 1);
  sub(out, swap12(a), -1);
  for (auto const &[x, v] : out) {
    if (x.deg() != 11 || x.balance() != 34 || x.f.c < 0 || x.d() < 0) {
      cerr << x << " " << v << endl;
      assert(false);
    }
  }
  marked = 1;
  return out;
}
