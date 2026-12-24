// Append to the coefficient action and ranker in ../plane-witt.cpp.
int main() {
  int n;
  cin >> n;
  assert(n > 0 && n < 1200);
  while (n--) {
    int k, a, c, len;
    cin >> k >> a >> c >> len;
    assert(c >= 0 && c < p && k <= 40 && a < k && len > 0);
    vec w(len);
    int weight = 0;
    for (int &x : w) {
      cin >> x;
      assert(x > 0);
      weight += x;
    }
    assert(weight == k - a);
    ops.push_back({k, a, c, w});
  }
  int r, tails, q, d;
  while (cin >> r >> tails >> q >> d) {
    R = r - 1;
    T = tails;
    assert(0 <= R && R <= N && 0 <= T && T <= R);
    assert(0 <= d && d < W && 0 <= q && q <= 4 && d < 64);
    basis(d);
    datum z;
    z.D = d;
    z.a.resize(r);
    for (int &v : z.a) {
      cin >> v;
      assert(0 <= v && v <= 150);
    }
    z.c = mat(r, vec(r));
    for (int i = 0; i < r; ++i)
      for (int j = i + 1; j < r; ++j) {
        cin >> z.c[i][j];
        assert(0 <= z.c[i][j] && z.c[i][j] <= 20);
        z.c[j][i] = z.c[i][j];
      }
    assert(cin && z.space(q) < 15000);
    int ri = z.rank(q + 1), ro = z.rank(q);
    assert(ri + ro <= z.space(q));
    cout << z.space(q) << " " << ri << " " << ro << "\n";
  }
}
