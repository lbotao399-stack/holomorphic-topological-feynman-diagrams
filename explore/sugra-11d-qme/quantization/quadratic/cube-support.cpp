#include <compare>
#include <pivot.hpp>
// The last index records the number of extra a,b poles.
struct Key {
  int M, r, A, B, n;
  auto operator<=>(Key const &) const = default;
};
struct State {
  int e, d, A, B, n;
  auto operator<=>(State const &) const = default;
};
// Count commuting factors and ghosts independently of the partition recursion.
using Counts = map<Key, pair<int, int>>;
Counts groups(int W, int B, int H, int cap) {
  map<State, int64_t> g{{{0, 0, 0, 0, 0}, 1}};
  auto add = [&](int e, int d, int A, int B1, int n, int multi) {
    map<State, int64_t> f;
    for (auto [s, k] : g)
      for (int t = 0; t <= multi; t++) {
        auto [e1, d1, a, b, m] = s;
        e1 += e * t;
        d1 += d * t;
        if (2 * e1 - d1 > 2 * W - B + 1 || e1 > W + 1)
          break;
        f[{e1, d1, a + t * A, b + t * B1, m + t * n}] += k;
      }
    g.swap(f);
  };
  // combinatorics for a,b quotient: a^-i b^-j -> B3^i A4^j, regular exponents determined
  // once n=i+j fixed; use A4 first, rest B3
  for (int i = 1; i <= W + 6; i++)
    for (int l = 0; l < i; l++) {
      int j = l, r = i - l;
      int e = 4 * j + 6 * r - 5;
      if (e <= W + 1)
        add(e, -j, 0, 0, 1, 1);
    }
  for (int j = 1; j <= W + 6; j++) {
    int e = 4 * j - 5;
    if (e <= W + 1)
      add(e, -j, 0, 0, 1, 1);
  }

  for (int n = 5; n <= W + 6; n++)
    for (int b = 0; b <= 1; b++)
      for (int i = n - b; i >= 2 - 2 * b; i -= 3) {
        int e = 2 * (n - 3);
        if (e <= W + 1)
          add(e, i, !b, b, 0, W + 1);
      }
  // B0,1
  add(2, 0, 0, 1, 0, W + 1);

  Counts amps;
  map<Key, int64_t> dims;
  for (auto [s, k] : g)
    if (s.n == H) {
      int K = W - s.e;
      if (K % 2)
        continue;
      for (int f = 0; 4 * f <= K; f++)
        for (int a = 0; 4 * f + 2 * a <= K; a++)
          for (int b = 0; 4 * f + 2 * a + 2 * b <= K; b++)
            for (int h = 0; h < cap && 4 * f + 2 * a + 2 * b + 6 * h <= K; h++) {
              int L =
                  (K - 4 * f - 2 * a - 2 * b - 6 * h) / 2; // regular A4, B3 excess over n
              int d = B + 2 * a + b + 2 * h - s.d;
              int maxN = (4 * L - d) / 2;
              for (int n = 0; n <= maxN; n++) {
                int A = d - 3 * L + 3 * n;
                if (A < 0 || A > n + L)
                  continue;
                int D = d + s.d + 6 * n;
                int w = W + 2 * n - 4 * f - 2 * a - 2 * b - 6 * h;
                int la = s.A + A, lb = s.B + L + n - A;
                int M = w - 2 * D + 6 * la + 4 * lb + 5 * H;
                check(M % 6 == 0);
                Key key{M / 6, D - H, la, lb, n};
                dims[key] += k;
              }
            }
    }
  for (auto [k, d] : dims) {
    auto [M, r, A, Bn, n] = k;
    int D = r + H, w = 2 * D - 6 * A - 4 * Bn + 6 * M - 5 * H;
    int hcount = 0;
    for (int h = 0; h < cap; h++)
      for (int a = 0; 2 * a <= D; a++) {
        int b = D - B - 2 * a - 2 * h - 6 * n;
        int f = W + 2 * n - 2 * a - 2 * b - 6 * h - w;
        if (b >= 0 && f >= 0 && f % 4 == 0)
          hcount++;
      }
    check(hcount > 0 && d % hcount == 0 && d / hcount < 1000000);
    amps[k] = {hcount, int(d / hcount)};
  }
  return amps;
}
struct Letter {
  int i, m;
  int kind; // -1 for ghosts j,k
};

int val(int i, int m, int b) {
  check(i >= 0 && i < 256 && m >= 0 && m < 64 && b >= -1 && b <= 1);
  return (b + 1) * 256 * 64 + m * 256 + i;
}
Letter readcode(int x) { return {x % 256, (x / 256) % 64, x / (256 * 64) - 1}; }
using Word = u16string;
using Idx = unordered_map<Word, int>;
// Positive ghosts (j,k) are ordered by k then j. Regular letters are
// partitioned by total degree, with the three degree-four letters first.
struct Base {
  Key k;
  int H;
  Word cur;
  vector<Word> words;
  Base(Key key, int h) : k(key), H(h) { odd(h, k.M, k.r + h, 1, 0); }
  void finish() {
    Word tmp = cur;
    sort(tmp.begin() + H, tmp.end());
    words.push_back(std::move(tmp));
  }
  void reg(int A, int B, int d, int m, int start = 5, int skip = 0) {
    int L = A + B;
    if (!L) {
      if (!m && !d)
        finish();
      return;
    }
    int W = d + B + 3 * m;
    if (d < 0 || m < 0 || L * start > W || 2 * A > d)
      return;
    for (int w = L == 1 ? W : start; w <= W / L; w++) {
      for (int b = 0; b <= 1; b++)
        if (b ? B : A)
          for (int t = L == 1 ? m : 0; t <= m && w - b - 3 * t >= 2 - 2 * b; t++) {
            int i = w - b - 3 * t;
            if (i > d)
              continue;
            int v = val(i, t, b);
            if (w == start && skip > v)
              continue;
            cur += v;
            reg(A - 1 + b, B - b, d - i, m - t, w, v);
            cur.pop_back();
          }
    }
  }
  void even(int d, int m) {
    int A = k.A, B = k.B;
    if (2 * A > d || d + B + 3 * m < 4 * (A + B))
      return;
    for (int a = max(0, k.n - B); a <= A && 4 * a <= d; a++)
      for (int b = max(0, k.n - a); b <= B && 4 * a + 3 * b <= d; b++)
        for (int c = 0; c <= m && b + c <= B; c++) {
          int D = d - 4 * a - 3 * b, q = m - c;
          int l = A + B - a - b - c, w = D + (B - b - c) + 3 * q;
          if (w < 5 * l || 2 * (A - a) > D)
            continue;
          cur.append(a, val(4, 0, 0));
          cur.append(b, val(3, 0, 1));
          cur.append(c, val(0, 1, 1));
          reg(A - a, B - b - c, D, q);
          cur.resize(H);
        }
  }
  void odd(int h, int M, int d, int j, int skip) {
    if (!h) {
      even(d, M);
      return;
    }
    if (M < j * h || d + M < 2 * k.A || d + 3 * M - 2 * j * h + k.B < 4 * (k.A + k.B))
      return;
    for (int t = j; t <= M / h; t++)
      for (int i = t == j ? skip : 0; i <= t; i++) {
        cur += val(i, t, -1);
        odd(h - 1, M - t, d + i, t, i + 1);
        cur.pop_back();
      }
  }
};
int insertghost(Word &x, int v) {
  auto it = lower_bound(x.begin(), x.end(), v);
  if (it != x.end() && *it == v)
    return 0;
  int a = (it - x.begin()) % 2 ? -1 : 1;
  x.insert(it, v);
  return a;
}
// Outgoing columns in the transpose.
template <typename F> void d_up(Word const &w, int h, F f) {
  // use 3 times action formula everywhere
  for (int t = 0; t < h; t++) {
    auto [j, k, b] = readcode(w[t]);
    if (j < 1 || k == 1)
      continue;
    for (int l = 1; l < k; l++)
      for (int i = 0; i <= l; i++) {
        int a = j - i - 1, m = k - l;
        if (a < 0 || a > m)
          continue;
        int r = val(i, l, -1), s = val(a, m, -1);
        if (r >= s)
          continue;
        int q = (a + 2) * (l - i) - (i + 2) * (m - a);
        if (!q)
          continue;
        Word z = w;
        z.erase(t, 1);
        q *= insertghost(z, s);
        if (!q)
          continue;
        q *= insertghost(z, r);
        if (!q)
          continue;
        f(z, (t % 2 ? 3 : -3) * q);
      }
  }
  for (int t = h; t < (int)w.size();) {
    auto [i, m, b] = readcode(w[t]);
    int l = t + 1;
    while (l < (int)w.size() && w[l] == w[t])
      l++;
    for (int k = 1; k <= m; k++)
      for (int j = 0; j <= k; j++) {
        int a = i + j + 1, n = m - k;
        if (n == 0 && a + b < 4)
          continue;
        int q = (j + 2) * (3 * i + 3 * m + 4 + b) + (k - j) * 3 * i;
        Word z = w;
        z[t] = val(a, n, b);
        sort(z.begin() + h, z.end());
        q *= insertghost(z, val(j, k, -1));
        if (q)
          f(z, q * (l - t));
      }
    t = l;
  }
}
// For the incoming columns enumerate the inverse replacements.
template <typename F> void d_down(Word const &w, int h, int thresh, F f) {
  int l0 = count(w.begin() + h, w.end(), val(4, 0, 0)) +
           count(w.begin() + h, w.end(), val(3, 0, 1));
  for (int t = 0; t < h; t++) {
    auto [j, k, b1] = readcode(w[t]);
    for (int s = t + 1; s < h; s++) {
      auto [a, m, b2] = readcode(w[s]);
      int q = (a + 2) * (k - j) - (j + 2) * (m - a);
      if (!q)
        continue;
      Word z = w;
      z.erase(s, 1);
      z.erase(t, 1);
      q *= insertghost(z, val(j + a + 1, k + m, -1));
      if (q)
        f(z, ((s + t) % 2 ? -3 : 3) * q);
    }
    for (int s = h; s < (int)w.size(); s++) {
      if (s > h && w[s] == w[s - 1])
        continue;
      auto [i1, m1, b] = readcode(w[s]);
      int i = i1 - j - 1, m = m1 + k;
      if (i < 2 - 2 * b || (l0 == thresh && !m1 && i1 + b == 4))
        continue;
      int q = (j + 2) * (3 * i + 3 * m + 4 + b) + (k - j) * 3 * i;
      int v = val(i, m, b);
      int times = 1 + count(w.begin() + h, w.end(), v);
      Word z = w;
      z[s] = v;
      sort(z.begin() + h, z.end());
      z.erase(t, 1);
      f(z, (t % 2 ? -1 : 1) * q * times);
    }
  }
}
pair<int, int> run(Key key, int h, size_t n) {
  Base b(key, h);
  check(b.words.size() == n);
  Idx up, down;
  Mat A, B;
  for (size_t i = 0; i < b.words.size(); i++) {
    auto const &w = b.words[i];
    d_up(w, h, [&](Word const &z, int u) {
      auto [it, inserted] = up.emplace(z, up.size());
      if (inserted)
        B.emplace_back();
      B[it->second].emplace_back(i, md(u));
    });
    d_down(w, h, key.n, [&](Word const &z, int u) {
      auto [it, inserted] = down.emplace(z, down.size());
      if (inserted)
        A.emplace_back();
      A[it->second].emplace_back(i, md(u));
    });
  }
  int u = B.size();
  {
    for (auto &c : A)
      combine(c);
    for (auto &c : B)
      combine(c);
    product(A, transpose(B, n), u);
  }
  Idx().swap(up);
  Idx().swap(down);
  V used(n);
  Sparse F(A, used), G(B, used);
  while (true) {
    auto c = F.choice(), d = G.choice();
    if (min(c, d) == INT64_MAX)
      break;
    if (c <= d) {
      G.remove_row(F.pi);
      F.step(used, nullptr);
    } else {
      F.remove_row(G.pi);
      G.step(used, nullptr);
    }
  }
  check(F.rank + G.rank <= int(n));
  return {F.rank, G.rank};
}
int main() {
  for (int frame : {0, 3}) {
    int h = frame == 0 ? 4 : 5;
    int W = 77 - 3 * (23 - frame - 14) - 9;
    int B = 23 - frame - 14 + 10;
    int cap = frame == 0 ? (W + 1) / 6 + 1 : 2;
    auto groupsHere = groups(W, B, h - 1, cap);
    check(groups(W, B, h + 3, cap).empty());
    int64_t dim = 0, incoming = 0, outgoing = 0;
    int blocks = 0;
    for (auto [key, tot] : groupsHere) {
      auto [copies, n] = tot;
      auto [i, j] = run(key, h - 1, n);
      dim += int64_t(copies) * n;
      incoming += int64_t(copies) * i;
      outgoing += int64_t(copies) * j;
      blocks += (i + j < n);
    }
    cout << "frame " << frame << " count " << h << " blocks " << groupsHere.size()
         << " normalized " << dim << " incoming " << incoming << " outgoing " << outgoing
         << " deficient_blocks " << blocks << " upper " << dim - incoming - outgoing
         << endl;
    if (frame == 3)
      check(dim == incoming + outgoing);
  }
}
