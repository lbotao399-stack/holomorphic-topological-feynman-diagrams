#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>
using namespace std;
#ifndef TEST_PRIME
#define TEST_PRIME 1009
#endif
constexpr int P = TEST_PRIME;
#define check(x)                                                               \
  do {                                                                         \
    if (!(x))                                                                  \
      throw runtime_error(string("check failed ") + #x + " at " +              \
                          to_string(__LINE__));                                \
  } while (false)
int md(int64_t x) { return (x % P + P) % P; }
int inv(int x) {
  int y = 1;
  check(x);
  for (int p = P - 2; p; p /= 2, x = md(x * x))
    if (p % 2)
      y = md(x * y);
  return y;
}

using V = vector<int>;
int action[48][48];
// Coefficient of A_{0,s} on Y_{i+1,1+3j}, with i+1 stripped off.
void parameters() {
  for (int j = 0; j < 46; j++)
    for (int s = 0; s + j < 46; s++) {
      int value = 0, bin = 1;
      for (int k = s - 1; k >= 0; k--) {
        bin = md(bin * int64_t(k + 1) * inv(s - k));
        int next = md((s - k) * bin * inv(2 * k + 2) +
                      int64_t(3) * (2 * k + 3) * value * inv(2));
        value = md(next * inv(3 * (s - k + j) - 1));
      }
      value = md(1 + 3 * value);
      for (int k = 0; k < s; k++)
        value = md(value * inv(3));
      action[s][j] = value;
      check(value);
    }
  for (int j = 0; j < 46; j++)
    for (int s = 0; s + j < 46; s++)
      for (int t = 0; s + t + j < 46; t++)
        check(md(action[s][j] * action[t][j + s] -
                 action[t][j] * action[s][j + t]) == 0);
}
using Col = vector<pair<int, int>>;
using Mat = vector<Col>;
void combine(Col &c) {
  sort(c.begin(), c.end());
  int t = 0;
  for (int i = 0; i < (int)c.size();) {
    int j = i + 1, v = c[i].second;
    while (j < (int)c.size() && c[j].first == c[i].first)
      v += c[j++].second;
    if (md(v))
      c[t++] = {c[i].first, md(v)};
    i = j;
  }
  c.resize(t);
}
Mat transpose(Mat const &A, int n) {
  Mat B(n);
  for (int j = 0; j < (int)A.size(); j++)
    for (auto [i, v] : A[j])
      B[i].push_back({j, v});
  return B;
}
void product(Mat const &A, Mat const &B, int k) {
  V touched, acc(k);
  for (auto const &col : A) {
    for (auto [j, v] : col)
      for (auto [i, c] : B[j]) {
        if (!acc[i])
          touched.push_back(i);
        acc[i] = md(acc[i] + v * c);
      }
    for (int i : touched)
      check(!acc[i]);
    touched.clear();
  }
}

// Sparse elimination. Only the marked columns in the middle row
// are omitted from the second rank, never from the product check.
int ranktest(Mat &cols, V &used) {
  V g(used.size());
  Mat piv(used.size());
  for (auto &c : cols) {
    c.erase(
        remove_if(c.begin(), c.end(), [&](auto p) { return used[p.first]; }),
        c.end());
    for (auto [i, v] : c)
      g[i]++;
  }
  stable_sort(cols.begin(), cols.end(),
              [](auto &x, auto &y) { return x.size() < y.size(); });
  int rank = 0;
  Col next;
  for (auto &c : cols) {
    while (!c.empty()) {
      auto score = [&](auto a) { return pair{g[a.first], a.first}; };
      auto [i, v] = *min_element(c.begin(), c.end(), [&](auto a, auto b) {
        return score(a) < score(b);
      });
      auto &p = piv[i];
      if (p.empty()) {
        int r = inv(v);
        for (auto &x : c)
          x.second = md(x.second * r);
        p = std::move(c);
        rank++;
        used[i] = 1;
        break;
      }
      next.clear();
      auto b = c.begin();
      for (auto [j, u] : p) {
        while (b != c.end() && b->first < j)
          next.push_back(*b++);
        int x = md(-v * u);
        if (b != c.end() && b->first == j) {
          x = md(x + b->second);
          b++;
        }
        if (x)
          next.emplace_back(j, x);
      }
      next.insert(next.end(), b, c.end());
      c.swap(next);
    }
  }
  return rank;
}
// Word = p,m,t, strictly increasing exterior s, then weakly increasing i+64*j.
// These are the two pole orders, the exponent of Y_{2,1}, the indices of
// A_{0,s} (s>=1) and the positive-weight Y_{i,3j+1}. The compulsory A_{0,0}
// contributes -1 to the weight and is not stored. No carry since i<64.

using W = u16string;

struct Basis {
  int weight, n;
  vector<tuple<int, int, int>> letters;
  Basis(int weight, int n) : weight(weight), n(n) {
    for (int k = 1; k <= weight + 1; k++)
      for (int j = 0; 3 * j <= k + 2; j++)
        letters.emplace_back(k, j, k + 2 - 3 * j + 64 * j);
  }
  template <class F> void run(int J, int N, F accept) {
    if (n < 0)
      return;
    W word(3, 0);
    auto even = [&](auto &&self, int remain, int needed, int start) -> void {
      if (!needed) {
        int len = (int)word.size() - 3 - n;
        int p = remain - len + N, m = remain - 2 * p;
        if (p >= 1 && m >= 2) {
          word[0] = p;
          word[1] = m;
          word[2] = 0;
          {
            W copy = word;
            sort(copy.begin() + 3 + n, copy.end());
            accept(copy);
          }
        }
        if (remain % 2) {
          p = (remain - 1) / 2;
          int a = N - len + p + 1;
          if (a >= 0) {
            word[0] = p;
            word[1] = 1;
            word[2] = a;
            {
              W copy = word;
              sort(copy.begin() + 3 + n, copy.end());
              accept(copy);
            }
          }
        }
      }
      for (int k = start; k < (int)letters.size(); k++) {
        auto [e, j, z] = letters[k];
        if (e + 3 > remain)
          break;
        if (j > needed || e + 3 + needed - j > remain)
          continue;
        word.push_back(z);
        self(self, remain - e, needed - j, k);
        word.pop_back();
      }
    };
    auto odd = [&](auto &&self, int left, int remain, int needed,
                   int start) -> void {
      if (!left) {
        even(even, remain, needed, 0);
        return;
      }
      for (int s = start; s <= needed; s++) {
        int j = left * s + left * (left - 1) / 2;
        if (j > needed || 3 * j - left + 3 > remain)
          break;
        word.push_back(s);
        self(self, left - 1, remain - 3 * s + 1, needed - s, s + 1);
        word.pop_back();
      }
    };
    odd(odd, n, weight + 1, J, 1);
  }
};
struct Index {
  unordered_map<W, int> ids;
  vector<W> words;
  void add(const W &w) {
    check(ids.emplace(w, ids.size()).second);
    words.push_back(w);
  }
};
Col differential(const W &w, int n, Index const &to) {
  Col out;
  auto add = [&](W const &v, int coeff) {
    auto it = to.ids.find(v);
    check(it != to.ids.end());
    out.emplace_back(it->second, md(coeff));
  };
  int start = 3 + n;
  for (int t = start; t < (int)w.size();) {
    int r = t + 1;
    while (r < (int)w.size() && w[r] == w[t])
      r++;
    int i = w[t] % 64, j = w[t] / 64;
    for (int s = 1; s <= j; s++) {
      int idx = lower_bound(w.begin() + 3, w.begin() + start, s) - w.begin();
      if (idx < start && w[idx] == s)
        continue;
      int coeff = (r - t) * (i + 1) * ((idx - 3) % 2 ? -1 : 1);
      coeff = md(int64_t(coeff) * action[s][j - s]);
      W v = w;
      v.erase(t, 1);
      v.insert(idx, 1, s);
      int k = i + 1 + 64 * (j - s);
      auto first = v.begin() + start + 1;
      if (k == 1) {
        if (--v[1])
          add(v, coeff);
      } else if (k == 2 && v[1] > 1) {
        // One translation relation, including differentiation of the first
        // pole.
        --v[1];
        int y = md(coeff * inv(2 * v[1]));
        if (v[1] >= 2) {
          W a = v;
          a[0]++;
          a[1]--;
          add(a, -v[0] * y);
        }
        for (int b = start + 1; b < (int)v.size();) {
          int f = b + 1;
          while (f < (int)v.size() && v[f] == v[b])
            f++;
          W a = v;
          a[f - 1]++;
          add(a, (v[b] % 64 + 1) * (f - b) * y);
          b = f;
        }
      } else {
        if (k == 2)
          v[2]++;
        else
          v.insert(lower_bound(first, v.end(), k), k);
        add(v, coeff);
      }
    }
    t = r;
  }
  combine(out);
  return out;
}
void solve(int h, int n) {
  int e = (107 + 3 * h + 3 * n) / 4;
  int charge = (10 * 11 + h + n - 1) / 4;
  check((h + n) % 4 == 3);
  cout << "frame " << h << " exterior " << n << " weight " << e << " charge "
       << charge << endl;
  int wmin = n * (3 * n + 1) / 2;
  Basis m(e, n), b(e, n + 1), a(e, n - 1);
  long long total = 0, left = 0, right = 0, slots = 0, gap = 0;
  for (int J = n * (n + 1) / 2; J <= e - 2; J++) {
    for (int N = -(e + 1); N <= e - 4 - wmin; N++) {
      // The two simultaneous gradings imply the fifth-root condition.
      if (3 * J - 2 * N != charge)
        continue;
      check((N - 4 * J + e) % 5 == 0);
      Index M;
      m.run(J, N, [&](W const &w) { M.add(w); });
      if (M.words.empty())
        continue;
      Index B;
      b.run(J, N, [&](W const &w) { B.add(w); });
      int size = M.words.size();
      Mat q, p;
      for (auto &w : M.words)
        q.push_back(differential(w, n, B));
      int count = 0;
      a.run(J, N, [&](W const &w) {
        Col c = differential(w, n - 1, M);
        count++;
        if (!c.empty())
          p.push_back(std::move(c));
      });
      product(p, q, B.words.size());
      V used(size);
      Mat qq = transpose(q, B.words.size());
      int ro = ranktest(qq, used);
      int ri = ranktest(p, used);
      int missing = size - ri - ro;
      check(missing == 0);
      cout << J << " " << N << " " << count << " " << size << " "
           << B.words.size() << " " << ri << " " << ro << " " << missing
           << endl;
      total += size;
      left += ri;
      right += ro;
      slots++;
      gap += missing;
    }
  }
  cout << "total " << e << " " << n << " " << slots << " " << total << " "
       << left << " " << right << " " << gap << endl;
}

int main() {
  parameters();
  cout << "prime " << P << endl;
  cout << "J N input middle output incoming outgoing remaining" << endl;
  for (int h : {0, 5, 7, 12})
    for (int n = 2; n <= 5; n++)
      if ((h + n) % 4 == 3)
        solve(h, n);
}
