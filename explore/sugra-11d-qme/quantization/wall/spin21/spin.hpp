#include "columns.hpp"
constexpr int P = 5, maxD = 8;
int kmax, nspin;
struct Jet {
  int x[P]{};
  void product(const Jet &v) {
    for (int i = kmax; i >= 0; i--) {
      int t = 0;
      for (int j = 0; j <= i; j++)
        t += x[j] * v.x[i - j];
      x[i] = t % p;
    }
  }
};
using Values = vector<Jet>;
template <int D> struct Spin {
  struct Matrix {
    int a[P][D][D]{};
  };
  using Space = vector<Matrix>;
  struct Label {
    int y[9][D][D]{};
  };
  vector<Label> mats;
  unordered_map<U, Space> memo;
  unordered_map<U, Values> traces;
  Space identity;
  Spin() {
    mats.resize(nspin);
    for (int r = 0; r < nspin; r++)
      for (int b = 1; b <= 8; b++)
        for (int i = 0; i < D; i++)
          for (int j = 0; j < D; j++) {
            int k = j ^ 1;
            mats[r].y[b][i][j] =
                (j % 2 ? 1 : -1) * int(mix(1234567ULL * r + 10000 * b +
                                           100 * min(i, k) + max(i, k) + 77) %
                                       p);
          }
    identity.resize(nspin);
    for (auto &v : identity)
      for (int j = 0; j < D; j++)
        v.a[0][j][j] = 1;
  }
  const Space &dyn(U w) {
    if (!w)
      return identity;
    auto [it, add] = memo.try_emplace(w);
    if (!add)
      return it->second;
    auto &z = it->second;
    z.resize(nspin);
    int ac = actlen(w >> 32);
    int len = ac + pass(w);
    auto put = [&](int b, int factor, U x) {
      auto &v = dyn(x);
      for (int h = 0; h < nspin; h++) {
        auto &a = mats[h].y[b];
        auto &c = z[h].a;
        for (int k = 0; k <= min(kmax, len); k++) {
          for (int i = 0; i < D; i++)
            for (int j = 0; j < D; j++) {
              int l = k - int(j > 1);
              if (l < 0 || l >= len)
                continue;
              int t = 0;
              auto &u = v[h].a[l][i];
              for (int r = 0; r < (l || len == 1 ? D : 2); r++)
                t += a[r][j] * u[r];
              c[k][i][j] += factor * t;
            }
        }
      }
    };
    if (ac)
      put((w >> 32) % 9, 1, Shape::pack((w >> 32) / 9, uint32_t(w)));
    for (int i = 0; i < 8; i++) {
      if (int b = get(w, i))
        put(i + 1, b,
            w - (U(1) << (i == 0   ? 0
                          : i == 1 ? 5
                                   : 9 + 3 * (i - 2))));
    }
    for (int h = 0; h < nspin; h++)
      for (int k = 0; k <= min(kmax, len); k++)
        for (int i = 0; i < D; i++)
          for (int j = 0; j < D; j++)
            z[h].a[k][i][j] = mod(z[h].a[k][i][j]);
    return z;
  }
  const Values &trace(U w) {
    auto [it, add] = traces.try_emplace(w);
    if (!add)
      return it->second;
    auto &out = it->second;
    out.resize(nspin);
    int ac = actlen(w >> 32);
    int b = 0;
    U x = w;
    if (ac) {
      b = (w >> 32) % 9;
      x = Shape::pack((w >> 32) / 9, uint32_t(w));
    }
    auto &v = dyn(x);
    for (int h = 0; h < nspin; h++)
      for (int k = 0; k <= kmax; k++) {
        int t = 0;
        if (ac) {
          for (int i = 0; i < D; i++) {
            int l = k - int(i > 1);
            if (l < 0)
              continue;
            for (int j = 0; j < (l ? D : 2); j++)
              t += v[h].a[l][i][j] * mats[h].y[b][j][i];
          }
        } else {
          for (int i = 0; i < D; i++)
            t += v[h].a[k][i][i];
        }
        out[h].x[k] = mod(t);
      }
    if (memo.size() * nspin * P * D * D > 65000000)
      memo.clear();
    return out;
  }
  void column(const Terms &t, vector<int> &out) {
    if (!nspin)
      return;
    Values v(nspin);
    for (auto &[k, s] : t)
      if (s) {
        for (auto &f : v) {
          f = Jet{};
          f.x[0] = 1;
        }
        int m = s;
        for (auto w : k) {
          if (!w)
            break;
          auto &u = trace(w);
          for (int h = 0; h < nspin; h++)
            v[h].product(u[h]);
          m = -m;
        }
        for (int h = 0; h < nspin; h++) {
          int z = 0;
          for (int j = 0; j <= kmax; j++)
            z += int(mix(55432ULL * h + j + 901) % p) * v[h].x[j];
          out[h] = mod(out[h] + 1LL * m * mod(z));
        }
      }
    if (traces.size() * nspin > 8000000)
      traces.clear();
  }
};

template <int d> struct Broader {
  int lo, hi;
  Spin<d> a;
  Spin<8> b;
  Broader(int delta) : lo(nspin), hi(delta) { nspin = lo + hi; }
  void column(const Terms &t, vector<int> &x) {
    nspin = lo;
    a.column(t, x);
    if (hi) {
      vector<int> y(hi);
      nspin = hi;
      b.column(t, y);
      copy(y.begin(), y.end(), x.begin() + lo);
    }
    nspin = lo + hi;
  }
};
