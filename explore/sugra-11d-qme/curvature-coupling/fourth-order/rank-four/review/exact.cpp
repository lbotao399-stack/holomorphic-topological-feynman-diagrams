#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using std::array;
using Z = __int128;
struct Row {
  int slot[6][4];
  long long coeff;
};
struct Term {
  uint64_t code;
  long long coeff;
};
int id[9][9][9][9];
int arg[9][4];
int delta[126];
long long determinant(array<int, 4> cols) {
  array<int, 4> perm{0, 1, 2, 3};
  long long answer = 0;
  do {
    long long value = 1;
    for (int i = 0; i < 4; i++) {
      value *= arg[cols[i]][perm[i]];
      for (int j = 0; j < i; j++)
        if (perm[i] < perm[j])
          value = -value;
    }
    answer += value;
  } while (std::next_permutation(perm.begin(), perm.end()));
  return answer;
}
void output(Z x) {
  if (x < 0) {
    std::cout << '-';
    x = -x;
  }
  if (x >= 10)
    output(x / 10);
  std::cout << int(x % 10);
}
int main() {
  std::vector<array<int, 4>> indices;
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < i; j++)
      for (int k = 0; k < j; k++)
        for (int l = 0; l < k; l++) {
          array<int, 4> value{l, k, j, i};
          indices.push_back(value);
          do {
            int s = indices.size();
            for (int u = 0; u < 4; u++)
              for (int v = 0; v < u; v++)
                if (value[v] > value[u])
                  s = -s;
            id[value[0]][value[1]][value[2]][value[3]] = s;
          } while (std::next_permutation(value.begin(), value.end()));
        }
  int m;
  std::cin >> m;
  std::vector<Row> basis(m);
  for (auto &row : basis) {
    std::cin >> row.coeff;
    for (auto &x : row.slot)
      for (auto &s : x)
        std::cin >> s;
  }
  array<int, 9> order{0, 1, 2, 3, 4, 5, 6, 7, 8};
  std::vector<Term> terms;
  terms.reserve(m * 362880);
  do {
    for (auto &row : basis) {
      long long z = row.coeff;
      array<int, 6> vars;
      int j = 0;
      for (auto &s : row.slot) {
        int v = id[order[s[0]]][order[s[1]]][order[s[2]]][order[s[3]]];
        assert(v != 0);
        if (v < 0)
          z = -z;
        vars[j++] = std::abs(v) - 1;
      }
      std::sort(vars.begin(), vars.end());
      uint64_t code = 0;
      for (auto &x : vars)
        code = (code << 7) + x;
      terms.push_back({code, z});
    }
  } while (std::next_permutation(order.begin(), order.end()));
  std::sort(terms.begin(), terms.end(),
            [](Term a, Term b) { return a.code < b.code; });
  int kept = 0;
  for (int i = 0; i < (int)terms.size();) {
    auto term = terms[i++];
    while (i < (int)terms.size() && term.code == terms[i].code)
      term.coeff += terms[i++].coeff;
    if (term.coeff)
      terms[kept++] = term;
  }
  terms.resize(kept);
  std::cerr << "kept " << kept << " terms\n";
  int count;
  std::cin >> count;
  for (int q = 0; q < count; q++) {
    for (auto &v : arg)
      for (int &j : v)
        std::cin >> j;
    for (int j = 0; j < 126; j++) {
      int64_t d = determinant(indices[j]);
      assert(-100000 < d && d < 100000);
      delta[j] = d;
    }
    Z value = 0;
    for (auto term : terms) {
      Z k = term.coeff;
      for (int j = 0; j < 6; j++) {
        k *= delta[term.code & 127];
        term.code >>= 7;
        if (!k)
          break;
      }
      value += k;
    }
    output(value);
    std::cout << '\n';
  }
}
