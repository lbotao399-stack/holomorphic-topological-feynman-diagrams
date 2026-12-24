// Compiled after the coefficient action and ranker in ../plane-witt.cpp.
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
  int r, tails, q, d;
  pair<int, int> prev{-1, -1};
  while (cin >> r >> tails >> q >> d) {
    R = r - 1;
    T = tails;
    assert(0 <= R && R <= N && 0 <= T && T <= R);
    int limit = R == 0 ? 48 : (R == 1 ? 46 : 43);
    assert(0 <= d && d <= limit && (R < 2 || d < W));
    pair<int, int> now{R, T};
    if (now != prev) {
      basis(limit);
      prev = now;
    }
    datum z;
    z.D = d;
    z.a.resize(r);
    for (int &x : z.a)
      cin >> x;
    z.c = mat(r, vec(r));
    for (int i = 0; i < r; ++i)
      for (int j = i + 1; j < r; ++j) {
        cin >> z.c[i][j];
        z.c[j][i] = z.c[i][j];
      }
    assert(cin && q >= 0 && z.space(q) < 15000);
    // The Python replay supplies the additional degree-five ranks.
    int ri = q < 4 ? z.rank(q + 1) : 0;
    int ro = q <= 4 ? z.rank(q) : 0;
    assert(ri + ro <= z.space(q));
    cout << z.space(q) << " " << ri << " " << ro << "\n";
  }
}
