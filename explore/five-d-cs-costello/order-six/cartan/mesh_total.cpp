// Simultaneous orbit collection for several factorial polynomials.
#define MERGED
#include "riesz_orbit.cpp"

// The input permutation changes the vertex and edge labels.
// For each diagonal orbit keep its least element and then minimize
// interior exponents under that stabilizer.
void include_graph(int count, const Perm &g, __int128 &mass) {
  int x[18];
  for (int i = 0; i < count; i++) {
    assert(fread(x, sizeof(int), n + 7, stdin) == size_t(n + 7));
    V order = {};
    I h = 0, c = x[n + 6];
    assert(c != 0 && accumulate(x, x + n + 6, 0) == 27 - n);
    for (int j = 0; j < n; j++) {
      assert(x[j] >= 0 && x[j] <= 9);
      h += x[j] * step(g.e[j]);
    }
    __int128 k = abs(c);
    for (int j = 0; j < 6; j++) {
      int a = g.v[j], p = x[n + j];
      assert(0 <= p && p <= 4);
      order[a] = p;
      int d = 1;
      for (auto [u, v] : edges)
        d += u == a || v == a;
      for (int t = 0; t < p; t++)
        k *= d;
    }
    mass += k;
    assert(mass < (I(1) << 61));
    pair<V, I> key{order, h};
    for (const auto &f : group) {
      V t = image(order, f);
      if (t <= key.first)
        key = min(key, make_pair(t, permute(h, f)));
    }
    heads[key.first].push_back({key.second, c});
  }
  size_t total = 0;
  for (auto &[d, a] : heads) {
    sort(a.begin(), a.end(), [](Term x, Term y) { return x.h < y.h; });
    int z = 0;
    for (Term t : a) {
      if (z && a[z - 1].h == t.h)
        a[z - 1].c += t.c;
      else
        a[z++] = t;
    }
    a.resize(z);
    a.erase(remove_if(a.begin(), a.end(), [](Term t) { return t.c == 0; }),
            a.end());
    a.shrink_to_fit();
    total += a.size();
  }
  fprintf(stderr, "head %zu\n", total);
}
int main(int argc, char **argv) {
  assert(argc == 2);
  FILE *cfg = fopen(argv[1], "r");
  assert(cfg);
  int files;
  assert(fscanf(cfg, "%d%d", &n, &files) == 2);
  assert(n >= 8 && n <= 11 && files > 0);
  for (int i = 0; i < n; i++) {
    int a, b;
    assert(fscanf(cfg, "%d%d", &a, &b) == 2);
    assert(0 <= a && a < b && b < 6);
    edges.emplace_back(a, b);
  }
  permutations();
  __int128 mass = 0;
  for (int f = 0; f < files; f++) {
    int count;
    assert(fscanf(cfg, "%d", &count) == 1 && count > 0 && count < 7000000);
    Perm g = {};
    for (int &x : g.v)
      assert(fscanf(cfg, "%d", &x) == 1 && x >= 0 && x < 6);
    for (int k = 0; k < n; k++)
      assert(fscanf(cfg, "%d", g.e + k) == 1 && g.e[k] >= 0 && g.e[k] < n);
    include_graph(count, g, mass);
  }
  assert(fgetc(stdin) == EOF);
  V b;
  for (auto &[d, t] : heads)
    if (!t.empty())
      sub(b, d, 0);
  precompute();
  collect([](const V &r, I h, I c) {
    I packed = 0;
    for (int i = 0; i < n; i++) {
      I a = (h >> (5 * i)) & 31;
      assert(a <= 6);
      packed += a << (3 * i);
    }
    for (int i = 0; i < 6; i++)
      packed += I(r[i] + 2) << (3 * (n + i));
    I row[] = {packed, c};
    assert(fwrite(row, sizeof(I), 2, stdout) == 2);
  });
}
