using Poly = map<Word, int>;
void put(Poly &z, Word const &w, int x) {
  auto &a = z[w];
  a = md(a + x);
}
int pick(int a, int b) {
  if (b > a || b < 0)
    return 0;
  int c = 1;
  for (int j = 1; j <= b; j++)
    c = md(c * (a - j + 1) * invs[j]);
  return c;
}
int rising(int a, int n) {
  int c = 1;
  for (int i = 0; i < n; i++)
    c = md(c * (a + 2 * i) * invs[2]);
  return c;
}
int fact(int n) {
  int c = 1;
  for (int j = 2; j <= n; j++)
    c = md(c * j);
  return c;
}
map<array<int, 3>, Poly> HP;
Poly const &power(int m, int v, int w) {
  array<int, 3> key = {m, v, w};
  if (auto f = HP.find(key); f != HP.end())
    return f->second;
  auto &z = HP[key];
  if (!m) {
    if (!v && !w)
      z[Word{}] = 1;
    return z;
  }
  if (m == 1) {
    if (w > 0)
      z[Word(1, code(Y, v, w))] = 1;
    return z;
  }
  for (int i = 0; i <= v; i++)
    for (int j = 1; j <= w - m + 1; j++)
      for (auto const &[u, c] : power(m - 1, v - i, w - j)) {
        auto t = u;
        Id x = code(Y, i, j);
        t.insert(lower_bound(t.begin(), t.end(), x), x);
        put(z, t, c);
      }
  return z;
}
using Change = vector<pair<Word, int>>;
map<array<int, 4>, Change> Cache;
Change const &deriv(Id g, int k, int add, bool basic) {
  int p = iv(g), s = iw(g), t = kind(g);
  if (t != Y)
    add = min(1, add);
  else
    add = min(s, add);
  if (k == 1)
    add = 0;
  array<int, 4> key = {g, k, add, basic};
  if (auto f = Cache.find(key); f != Cache.end())
    return f->second;
  auto &out = Cache[key];
  Poly a;
  auto binary = [&](Id u, Id v, int c) {
    if (u == v)
      return;
    Word w{u, v};
    if (v < u) {
      swap(w[0], w[1]);
      c = -c;
    }
    put(a, w, c);
  };
  if (k == 1) {
    put(a, Word(1, code(t, p + 1, s)), p + 1);
  } else if (k == 2) {
    if (t == Y)
      put(a, Word(1, code(t, p, s + 1)), s + 1);
    else {
      if (t == D)
        put(a, Word(1, code(A, p + 1, s)), (p + 1) * invs[2 * s + 2]);
      if (add)
        for (int i = 0; i <= p; i++)
          binary(code(t, p - i, s + 1), code(Y, i, 1), t == A ? s + 1 : (2 * s + 3) * invs[2]);
    }
  } else {
    generate(g, basic);
    for (auto [u, v, c] : linear[g])
      binary(u, v, c);
    if (t != Y && add) {
      for (int v = 1; v <= p; v++)
        for (int i = 0; i + v <= p; i++) {
          Id u = code(D, v, 0), b = code(t, p - i - v, s + 1), h = code(Y, i, 1);
          if (u == b)
            continue;
          int c = t == A ? s + 1 : (2 * s + 3) * invs[2];
          if (u < b)
            put(a, Word{u, b, h}, -c);
          else
            put(a, Word{b, u, h}, c);
        }
    }
    if (t == Y)
      for (int q = 1; q <= add; q++) {
        int coeff = md(rising(3, q) * inv(fact(q + 1)) * (s + 1));
        for (int v = 0; v <= p; v++) {
          Id c = code(D, v, q);
          for (auto const &[h, e] : power(q + 1, p - v, s + 1))
            put(a, Word(1, c) + h, -coeff * e);
        }
        if (q + 1 > s)
          continue;
        for (int v = 0; v <= p + 1; v++) {
          Id c = code(A, v, q);
          for (auto const &[h, e] : power(q + 1, p + 1 - v, s))
            put(a, Word(1, c) + h, -(p + 1) * invs[q + 1] * e);
          for (int j = 0; j <= q; j++) {
            int d = md(1LL * invs[2] * pick(q, j) * rising(3, j) * rising(1, q - j) *
                       inv(fact(q + 1)) * invs[j + 1]);
            for (int i = 0; i <= p + 1 - v; i++)
              for (int l = q - j; l <= s - j - 1; l++) {
                int zpart = md(v + (i ? 2 * (q + 1) * invs[2 * (q - j) - 1] * i : 0));
                int multiplier = md(1LL * d * zpart * (s - l) * invs[l + 1]);
                if (!multiplier)
                  continue;
                for (auto const &[u, e] : power(q - j, i, l))
                  for (auto const &[w, b] : power(j + 1, p + 1 - v - i, s - l)) {
                    auto h = u + w;
                    sort(h.begin(), h.end());
                    put(a, Word(1, c) + h, -multiplier * e * b);
                  }
              }
          }
        }
      }
  }
  for (auto const &[z, c] : a)
    if (c)
      out.push_back({z, c});
  return out;
}
int mergec(Word &z, Word const &seq, int sign) {
  for (auto it = seq.rbegin(); it != seq.rend(); ++it) {
    if (kind(*it) == Y)
      append(z, *it);
    else {
      sign *= addext(z, *it);
      if (!sign)
        break;
    }
  }
  return sign;
}
template <class Func> void Apply(Word const &u, int k, int add, bool basic, Func f) {
  int sign = 1;
  for (int i = 1; i < int(u.size()); i++) {
    Id g = u[i];
    bool vec = kind(g) != Y;
    if (i > 1 && !vec && u[i - 1] == g)
      continue;
    int cnt = 1;
    if (!vec)
      while (i + cnt < int(u.size()) && u[i + cnt] == g)
        cnt++;
    Word base = u;
    base.erase(i, 1);
    for (auto const &[seq, c] : deriv(g, k, add, basic)) {
      Word z = base;
      int val = mergec(z, seq, c * cnt * (vec ? sign : 1));
      if (val)
        f(z, md(val));
    }
    if (vec)
      sign = -sign;
  }
}
struct Full {
  Profile r;
  int M;
  Full(Profile t) : r(t), M((2 * t.T - 5 + t.h + t.n) / 4) {}
  int budget(Word const &w) const {
    int g = M + r.hi;
    for (int i = 1; i < int(w.size()) && kind(w[i]) != Y; i++)
      g -= iw(w[i]);
    return g;
  }

  template <class Emit> void expand(Word w, bool y, Emit emit) {
    int p = w[0];
    int add = budget(w);
    ck(p > 1 && add >= 0);
    auto l = lower_bound(w.begin() + 1, w.end(), L);
    if (l != w.end() && *l == L) {
      Word u = w;
      u[0]--;
      u.erase(l - w.begin(), 1);
      Apply(u, 1, 0, r.basic, [&](Word const &z, int c) { emit(z, y, md(c * invs[p - 1])); });
      if (y) {
        auto z = u;
        int c = addext(z, C);
        if (c)
          emit(z, 0, md(c * invs[p - 1]));
      }
    } else {
      ck(y && binary_search(w.begin() + 1, w.end(), U));
      Word u = w;
      u[0]--;
      u.erase(lower_bound(u.begin() + 1, u.end(), U));
      int div = invs[2 * p - 2];
      Apply(u, 2, add, r.basic, [&](Word const &z, int c) { emit(z, 1, md(c * div)); });
      Apply(u, 0, add, r.basic, [&](Word const &z, int c) { emit(z, 0, md(-c * div)); });
      auto z = u;
      int c = addext(z, code(D, 0, 1));
      if (c) {
        append(z, F);
        emit(z, 0, md(-3 * (p - 1) * invs[2] * div * c));
      }
      if (!r.basic) {
        z = u;
        c = addext(z, B);
        if (c)
          emit(z, 0, md(-(3 * p - 1) * invs[2] * div * c));
      }
    }
  }
  template <class Emit> void direct(Word const &w, Emit emit) {
    int add = budget(w);
    ck(add >= 0);
    if (w[0]) {
      auto norm = [&](Word const &z, int c) { emit(z, true, c); };
      Apply(w, 0, add, r.basic, norm);
      auto z = w;
      int c = addext(z, code(D, 0, 1));
      if (c) {
        append(z, F);
        norm(z, md(c * 3 * (w[0] + 1) * invs[2]));
      }
      if (!r.basic) {
        z = w;
        c = addext(z, B);
        if (c)
          norm(z, md(c * 3 * (w[0] + 1) * invs[2]));
      }
    } else {
      Apply(w, 0, add, r.basic, [&](Word z, int c) {
        z[0] = 1;
        append(z, L);
        emit(z, false, md(-c));
      });
      auto tangent = [&](int k, Id id, int mul) {
        Apply(w, k, add, r.basic, [&](Word z, int c) {
          z[0] = 1;
          append(z, id);
          emit(z, true, md(c * mul));
        });
      };
      tangent(1, U, -2);
      tangent(2, L, 1);
    }
  }
};
