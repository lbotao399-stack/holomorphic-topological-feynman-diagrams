// Vertical vector fields at a rank-two pencil. Lexicographic pair (j,i).
#include "../odd/mixed/panels.hpp"
#include "../quadratic/regular/pivot.hpp"
using Word = u16string;
vector<Word> basis(int d, int s, int r, bool translation) {
  vector<Word> out;
  Word w;
  auto walk = [&](auto self, int t, int l, int lo) -> void {
    int k = w.size();
    if (k == d + s) {
      if (!t && !l)
        out.push_back(w);
      return;
    }
    int start = k + 1 == d + s ? 64 * t + l : lo;
    if (start < lo)
      return;
    for (int f = start; f <= 64 * t + l; f++) {
      if (f % 64 > l) {
        f |= 63;
        continue;
      }
      if (!k && translation && f)
        break;
      w += char16_t(f);
      self(self, t - f / 64, l - f % 64, k + 1 == d ? 0 : f + (k < d));
      w.pop_back();
    }
  };
  check(d > 0 && r + d + s < 64);
  walk(walk, r, r + d + s, 0);
  return out;
}
int bound(int d, int s, int r, int *dim) {
  auto src = basis(d, s, r, true);
  unordered_map<Word, int> ix;
  int b = 0;
  vector<Word> proj;
  // Every nonfree word has one distinguished symmetric slot. Acting
  // on it by the translation gives the unique pivot above a B word.
  auto freeword = [&](const Word &w) {
    return !s || w.back() % 64 == 0 || (s > 1 && w[w.size() - 2] == w.back());
  };
  for (auto const &w : basis(d - 1, s, r, false)) {
    b += w[0] != 0;
    if (!s || w[0] != 0 || freeword(w)) {
      ix.emplace(w, (int)ix.size());
      proj.push_back(w);
    }
  }
  int n = ix.size();
  cerr << "d " << d << " s " << s << " r " << r << " matrix " << src.size()
       << " x " << n << " B " << b << endl;
  *dim = src.size() - b;
  Mat mat;
  for (auto const &w : src) {
    Col out;
    for (int i = 0; i < d; i++)
      for (int j = i + 1; j < d + s; j++) {
        int c = (1 + w[i] / 64) * (w[j] % 64) - (1 + w[j] / 64) * (w[i] % 64);
        if (!c)
          continue;
        char16_t u = w[i] + w[j] - 1;
        Word z = w;
        z.erase(j, 1);
        z.erase(i, 1);
        if (j < d) {
          int t = lower_bound(z.begin(), z.begin() + d - 2, u) - z.begin();
          if (t < d - 2 && z[t] == u)
            continue;
          z.insert(t, 1, u);
          if ((i + j + t) % 2)
            c = -c;
        } else {
          int t = lower_bound(z.begin() + d - 1, z.end(), u) - z.begin();
          z.insert(t, 1, u);
          if (!(i % 2))
            c = -c;
        }
        if (!s || z[0] || freeword(z))
          out.emplace_back(ix.at(z), md(c));
      }
    combine(out);
    mat.push_back(std::move(out));
  }

  if (s) {
    // Eliminate B rows first. Project the image inside K onto its free words.
    vector<int> order(n), label(n, -1), pivot(n, -1), val(n);
    iota(order.begin(), order.end(), 0);
    stable_sort(order.begin(), order.end(), [&](int i, int j) {
      if (!proj[i][0] || !proj[j][0])
        return proj[i][0] && !proj[j][0];
      return proj[i].back() % 64 < proj[j].back() % 64;
    });
    for (int i = 0; i < n; i++)
      label[order[i]] = i;
    for (int i = 0; i < (int)src.size(); i++) {
      if (freeword(src[i]))
        continue;
      Word w = src[i].substr(1);
      --w.back();
      int k = label[ix.at(w)];
      check(k < b && pivot[k] == -1);
      pivot[k] = i;
      for (auto [j, t] : mat[i]) {
        check(label[j] >= k);
        if (label[j] == k)
          val[k] = inv(t);
      }
      check(val[k] > 0);
    }
    Mat a;
    vector<int> v(n), seen(n, -1), touched;
    for (int i = 0; i < (int)src.size(); i++) {
      if (!freeword(src[i]))
        continue;
      priority_queue<int, V, greater<int>> q;
      auto add = [&](int idx, int scale) {
        for (auto [j, x] : mat[idx]) {
          int k = label[j];
          if (seen[k] != i) {
            if (k < b)
              q.push(k);
            else
              touched.push_back(k);
            seen[k] = i;
          }
          v[k] = md(v[k] + scale * x);
        }
      };
      add(i, 1);
      while (!q.empty()) {
        int j = q.top();
        q.pop();
        if (v[j])
          add(pivot[j], md(-v[j] * val[j]));
        check(!v[j]);
      }
      Col c;
      for (int j : touched)
        if (v[j]) {
          c.emplace_back(j - b, v[j]);
          v[j] = 0;
        }
      sort(c.begin(), c.end());
      a.push_back(std::move(c));
      touched.clear();
    }
    check((int)a.size() == *dim);
    mat.swap(a);
    n -= b;
  }
  V used(n);
  Sparse ga(mat, used);
  while (ga.choice() < 60000 && ga.cost < 20000000)
    ga.step(used, nullptr);
  V sel(n, -1);
  int nr = 0, nc = 0;
  for (int i = 0; i < n; i++)
    if (ga.degree[i])
      sel[i] = nr++;
  for (auto const &x : ga.col)
    nc += !x.empty();
  ga.stats();
  cerr << endl;
  check(1LL * nr * nc < 460000000);
  if (nr && nc) {
    dense::Matrix a(nr, nc);
    int j = 0;
    for (auto const &x : ga.col)
      if (x.size()) {
        for (auto [i, t] : x)
          a.a[sel[i]][j] = t;
        j++;
      }
    ga.rank += a.rank().size();
  }
  cout << "A " << src.size() << " B " << b << " rank " << ga.rank + (s ? b : 0)
       << " ";
  return ga.rank - (s ? 0 : b);
}
void verify(int h, int r, int s) {
  int d = h + 2, dim, other;
  cout << h << " " << r << " " << s << " ";
  int a = bound(d, s, r, &dim), b = bound(d + 1, s, r, &other);
  cout << "result " << dim << " " << a << " " << b << " residual "
       << dim - a - b << endl;
  check(dim == a + b);
}
#ifndef VERTICAL_LIBRARY
int main() {
  for (auto [h, r, s] : vector<array<int, 3>>{{1, 5, 1},
                                              {1, 5, 2},
                                              {1, 6, 0},
                                              {1, 6, 1},
                                              {1, 7, 0},
                                              {2, 7, 1},
                                              {2, 7, 2},
                                              {2, 10, 0},
                                              {2, 10, 1},
                                              {2, 13, 0}})
    verify(h, r, s);
}
#endif
