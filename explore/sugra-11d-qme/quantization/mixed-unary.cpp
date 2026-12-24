// Relative to the two translations, both ideal indices start at one.
// A label has species E or B, index i and Taylor exponent v.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

using namespace std;
constexpr int prime = 251;
int inverse[prime];

struct Label {
  int species, i, v;
  auto operator<=>(const Label &) const = default;
};

using Word = vector<Label>;
using Column = vector<pair<int, int>>;

vector<Word> words(int n, int m, int b, int d) {
  vector<Word> ans;
  Word w;
  auto visit = [&](auto &&self, int n, int m, int d) -> void {
    if (d < 0 || m < n)
      return;
    if (!n) {
      if (!m && !d)
        ans.push_back(w);
      return;
    }
    for (int i = n == 1 ? m : 1; i <= m + 1 - n; i++)
      for (int v = n == 1 ? d : 0; v <= d; v++) {
        Label l{int(n <= b), i, v};
        if (!w.empty() && w.back() >= l)
          continue;
        w.push_back(l);
        self(self, n - 1, m - i, d - v);
        w.pop_back();
      }
  };
  if (b <= n)
    visit(visit, n, m, d);
  auto level = [](const Word &x) {
    return count_if(x.begin(), x.end(), [](Label l) { return l.v >= 2; });
  };
  stable_sort(ans.begin(), ans.end(),
              [&](auto &x, auto &y) { return level(x) < level(y); });
  return ans;
}

struct Boundary {
  map<Word, int> idx;
  Boundary(const vector<Word> &rows) {
    for (int i = 0; i < int(rows.size()); i++)
      assert(idx.emplace(rows[i], i).second);
  }

  Column operator()(const Word &w) const {
    Column col;
    for (int i = 0; i < int(w.size()); i++)
      for (int j = i + 1; j < int(w.size()); j++) {
        auto x = w[i], y = w[j];
        if (x.species)
          continue;
        int a = 2 * (x.i + 1) * y.v - (2 * y.i + 2 - y.species) * x.v;
        if (!a)
          continue;
        Label z{y.species, x.i + y.i, x.v + y.v - 1};
        Word u = w;
        u.erase(u.begin() + j);
        u.erase(u.begin() + i);
        auto t = lower_bound(u.begin(), u.end(), z);
        if (t != u.end() && *t == z)
          continue;
        if ((i + j + (t - u.begin())) % 2)
          a = -a;
        u.insert(t, z);
        col.emplace_back(idx.at(u), a);
      }
    return col;
  }
};

struct Rank {
  vector<Column> piv;
  vector<long long> row;
  int count = 0;
  Rank(int n) : piv(n), row(n) {}
  bool add(const Column &c) {
    int last = -1;
    for (auto [i, x] : c) {
      row[i] += x;
      last = max(last, i);
    }
    for (int i = last; i >= 0; i--) {
      int a = (row[i] % prime + prime) % prime;
      row[i] = 0;
      if (!a)
        continue;
      if (piv[i].empty()) {
        piv[i].emplace_back(i, 1);
        for (int j = 0; j < i; j++) {
          int r = (row[j] % prime + prime) * inverse[a] % prime;
          row[j] = 0;
          if (r)
            piv[i].emplace_back(j, r);
        }
        count++;
        return true;
      }
      for (auto [j, r] : piv[i])
        if (j != i)
          row[j] -= a * r;
    }
    return false;
  }
};

void test(int m, int b, int d) {
  auto a = words(3, m, b, d - 1);
  auto v = words(4, m, b, d);
  auto c = words(5, m, b, d + 1);
  Boundary left(a), right(v);
  Rank r(a.size()), s(v.size());
  vector<bool> used;
  vector<Column> columns;
  for (auto &w : v)
    used.push_back(r.add(left(w)));
  for (auto &w : c) {
    auto col = right(w);
    map<int, int> square;
    for (auto [i, x] : col)
      for (auto [j, y] : left(v[i]))
        square[j] += x * y;
    for (auto [j, x] : square)
      assert(!x);
    erase_if(col, [&](auto e) { return used[e.first]; });
    if (!col.empty())
      columns.push_back(std::move(col));
  }
  stable_sort(columns.begin(), columns.end(),
              [](auto &x, auto &y) { return x.size() < y.size(); });
  for (auto &col : columns)
    s.add(col);
  int h = int(v.size()) - r.count - s.count;
  int want = 0;
  if (m == 9 && b <= 1)
    want = b + 1;
  if (m == 10 && b <= 1)
    want = 2 - b;
  assert(h == want);
  cout << m << ' ' << b << ' ' << d << ' ' << v.size() << ' ' << r.count
       << ' ' << s.count << ' ' << h << '\n';
}

int main() {
  for (int i = 1; i < prime; i++)
    for (int j = 1; j < prime; j++)
      if (i * j % prime == 1)
        inverse[i] = j;
  cout << "m b d dimension first-rank second-rank remaining-mod-251\n";
  for (int m = 9; m <= 11; m++)
    for (int b = 0; b <= 4; b++) {
      if (m < 11 && b <= 1)
        test(m, b, 3);
      test(m, b, 10 - b);
    }
}
