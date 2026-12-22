// Reuse the two-row alternations and symmetrized cyclic matrix tests.
#include <tuple>
#define CYCLIC19_LIBRARY
#include "cyclic19/cyclic.cpp"

// Cyclic invariance moves the second commutator onto the first one.
// After fixing the two partners from row two, the row-one term is
// -sum_i tr(sym(X without X_i) [[X_i,U],V]), up to one common factor.
struct Lower {
  Program A, B;
  struct Term {
    int nine, word, two, c;
  };
  vector<vector<Term>> cols;
  unordered_map<U, int> brackets;
  int bracket(int a, int b) {
    U key = U(a) + (U(b) << 32);
    auto [it, fresh] = brackets.try_emplace(key);
    if (fresh) {
      it->second = A.operands.size();
      A.operands.emplace_back(a, b);
    }
    return it->second;
  }
  void cut(const Position &q, int c, vector<Term> &col) {
    auto &x = q[0], &y = q[1];
    for (int i = 0; i < 10; i++) {
      if (i && x[i - 1] == x[i])
        continue;
      int m = count(x.begin(), x.end(), x[i]);
      Block z{};
      int g = 0;
      for (int k = 0; k < 10; k++)
        if (k != i)
          z[g++] = x[k];
      int id = A.build(z), v = A.word(x[i]);
      for (int j = 0; j < 4; j++)
        for (int k = j + 1; k < 4; k++) {
          if (j && y[j - 1] == y[j])
            continue;
          if (k != j + 1 && y[k - 1] == y[k])
            continue;
          if (x[i] == y[j])
            continue;
          int a = count(y.begin(), y.begin() + 4, y[j]),
              b = count(y.begin(), y.begin() + 4, y[k]);
          int w = y[j] == y[k] ? a * (a - 1) / 2 : a * b;
          int l = A.word(y[j]), r = A.word(y[k]);
          Block t{};
          int pos = 0;
          for (int h = 0; h < 4; h++)
            if (h != j && h != k)
              t[pos++] = y[h];
          col.push_back(
              {id, bracket(bracket(v, l), r), B.build(t), mod(-c * m * w)});
        }
    }
  }
  void build(const M &v) {
    vector<Term> col;
    for (auto &[x, y] : v)
      if (mod(y))
        cut(x, mod(y), col);
    cols.push_back(std::move(col));
  }
  vector<int> eval(int tag) {
    A.eval(19 + 3 * tag);
    B.eval(20 + 3 * tag);
    vector<int> ans;
    for (auto &col : cols) {
      long long t = 0;
      for (auto &term : col) {
        auto &u = A.all[term.nine], &v = A.vals[term.word];
        int s = 0;
        for (int i = 0; i < d; i++)
          for (int j = 0; j < d; j++)
            s += u.x[i][j] * v.x[j][i];
        t += 1LL * mod(s) * term.c * B.traces[term.two];
      }
      ans.push_back(mod(t));
    }
    return ans;
  }
};
int main() {
  int m, target;
  string shape;
  while (cin >> m >> shape >> target) {
    assert((m == 12 || m == 14 || m == 16) && target > 0 && target <= 63);
    Young y(shape);
    int n = y.lab.size();
    vector<Plan> plans;
    for (int i = 0; i < target; i++)
      plans.emplace_back(n, m);
    Rank test(target);
    auto check = [&](auto &a, int count) {
      for (auto &plan : plans) {
        M v;
        y.build(plan, v);
        a.build(v);
      }
      for (int tag = 0; tag < count && test.rank < target; tag++)
        test.push(a.eval(tag));
      cout << " " << a.signature << " " << test.rank;
    };
    cout << m << " " << shape << " " << target;
    {
      Table a;
      a.signature = m == 12 ? 66 : m == 14 ? 104 : 88;
      check(a, target + 4);
    }
    if (test.rank < target && m == 16) {
      Table b;
      b.signature = 106;
      check(b, target + 4);
    }
    if (test.rank < target && m == 14) {
      assert(n == 19);
      Lower b;
      for (auto &plan : plans) {
        M v;
        y.build(plan, v);
        b.build(v);
      }
      for (int tag = 0; tag < 4 && test.rank < target; tag++)
        test.push(b.eval(tag));
      cout << " 1002 " << test.rank;
    }
    assert(test.rank == target);
    cout << endl;
  }
  assert(cin.eof());
}
