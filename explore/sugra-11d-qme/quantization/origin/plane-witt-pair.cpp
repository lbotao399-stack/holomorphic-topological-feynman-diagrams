#include <random>

int main() {
  int n;
  cin >> n;
  while (n--) {
    int k, a, c, l;
    cin >> k >> a >> c >> l;
    vec w(l);
    for (int &x : w)
      cin >> x;
    ops.push_back({k, a, c, w});
  }
  int q, rep;
  while (cin >> R >> T >> q >> rep) {
    datum z;
    cin >> z.D;
    basis(z.D);
    z.a.resize(R + 1);
    for (auto &a : z.a)
      cin >> a;
    z.c = mat(R + 1, vec(R + 1));
    for (int i = 0; i <= R; ++i)
      for (int j = i + 1; j <= R; ++j) {
        cin >> z.c[i][j];
        z.c[j][i] = z.c[i][j];
      }
    int h = z.space(q), l = z.space(q - 1);
    using sp = vector<pair<int, int>>;
    vector<sp> piv(l), dep(h);
    vec loc(l, -1), scale(h, 1);
    mt19937 gen(3941971);
    mat samples(rep, vec(h));
    int col = 0, free = 0;
    for (int k : gon(q))
      for (int i = 0; i < z.dim(z.D - k); ++i) {
        vec y(l);
        for (auto &e : ops)
          if (e.k == k) {
            int d = z.D - k;
            vec x(z.dim(d));
            x[i] = e.c;
            for (auto it = e.w.rbegin(); it != e.w.rend(); ++it) {
              x = z.act(d, *it, x);
              d += *it;
            }
            int o = z.offset(q - 1, e.a);
            for (int j = 0; j < (int)x.size(); ++j)
              y[o + j] += x[j];
          }
        bool fresh = true;
        for (int j = 0; j < l; ++j) {
          int f = (y[j] % p + p) % p;
          if (!f)
            continue;
          if (loc[j] < 0) {
            int unit = inverse(f);
            scale[col] = unit;
            loc[j] = col;
            for (int a = j; a < l; ++a)
              if (int z = (y[a] % p + p) * unit % p)
                piv[j].emplace_back(a, z);
            fresh = false;
            break;
          }
          for (auto [a, b] : piv[j])
            y[a] = (y[a] - f * b) % p;
          dep[col].emplace_back(loc[j], f);
        }
        if (fresh) {
          for (auto &x : samples)
            x[col] = gen() % p;
          ++free;
        }
        ++col;
      }
    assert(col == h);
    cout << h << " " << free << "\n";
    for (auto &x : samples) {
      for (int i = h - 1; i >= 0; --i) {
        x[i] = (x[i] * scale[i]) % p;
        for (auto [j, d] : dep[i])
          x[j] = (x[j] - x[i] * d) % p;
      }
      for (int a : x)
        cout << (a + p) % p << " ";
      cout << "\n";
    }
  }
}
