// Prefix the finite-field type from color-spans/values.cpp using periods5.py.
struct Term {
  F weight;
  int four[4], free[7];
};
struct Network {
  F factor;
  int marks[3];
  F cycle[12][5], avg[64][12][2], weight[64];
  std::vector<Term> terms;
  void read() {
    int n;
    std::cin >> factor.v >> n;
    terms.resize(n);
    for (auto &t : terms) {
      std::cin >> t.weight.v;
      for (int &z : t.four)
        std::cin >> z;
      for (int &z : t.free)
        std::cin >> z;
    }
    for (int &z : marks)
      std::cin >> z;
    for (auto &row : cycle)
      for (auto &z : row)
        std::cin >> z.v;
    for (int i = 0; i < 64; ++i) {
      std::cin >> weight[i].v;
      for (auto &row : avg[i])
        for (auto &z : row)
          std::cin >> z.v;
    }
    assert(std::cin);
  }
  F polynomial(const F *T, F expected) {
    F M[5][10]{}, U = 1;
    for (int i = 0; i < 5; ++i) {
      M[i][i + 5] = 1;
      for (int j = 0; j < 5; ++j)
        for (int e = 0; e < 12; ++e)
          M[i][j] += cycle[e][i] * cycle[e][j] * T[e];
    }
    for (int i = 0; i < 5; ++i) {
      U = U * M[i][i];
      F z = M[i][i].inverse();
      for (int j = i; j < 10; ++j)
        M[i][j] = M[i][j] * z;
      for (int j = 0; j < 5; ++j)
        if (i != j) {
          F v = M[j][i];
          for (int k = i; k < 10; ++k)
            M[j][k] -= v * M[i][k];
        }
    }
    assert(U.v == expected.v);
    F H[12][12]{};
    for (int i = 0; i < 12; ++i) {
      F z[5]{};
      for (int j = 0; j < 5; ++j)
        for (int k = 0; k < 5; ++k)
          z[j] += cycle[i][k] * M[k][5 + j];
      for (int j = 0; j < 12; ++j)
        for (int k = 0; k < 5; ++k)
          H[i][j] += z[k] * cycle[j][k];
    }
    F current[64][22];
    for (int m = 0; m < 64; ++m)
      for (int i = 0; i < 11; ++i)
        for (int d = 0; d < 2; ++d) {
          F a = avg[m][i][d];
          for (int j = 0; j < 12; ++j)
            a -= H[i][j] * T[j] * avg[m][j][d];
          current[m][2 * i + d] = a;
        }
    F sum = 0;
    for (auto &t : terms) {
      auto [i, j, k, l] = t.four;
      F haf = H[i][j] * H[k][l] + H[i][k] * H[j][l] + H[i][l] * H[j][k];
      F inner = 0;
      for (int m = 0; m < 64; ++m) {
        const F *v = current[m];
        const auto &e = t.free;
        F a = v[e[0]] * v[e[1]], b = v[e[2]] * v[e[3]], c = v[e[4]] * v[e[5]];
        inner += (a * b) * (c * (v[e[6]] * weight[m]));
      }
      sum += t.weight * haf * inner;
    }
    F fac = factor * T[11].inverse();
    for (int e : marks)
      fac = fac * T[e];
    return sum * fac * U * U * U * U * U;
  }
};
} // namespace
int main() {
  Network nets[2];
  for (auto &net : nets)
    net.read();
  F T[12], U;
  while (std::cin >> U.v) {
    for (auto &t : T)
      std::cin >> t.v;
    assert(std::cin);
    std::cout << nets[0].polynomial(T, U).v << " " << nets[1].polynomial(T, U).v
              << "\n";
  }
}
