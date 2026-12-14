// Ordinary integer segment lengths on a tensor grid. Reuse the Montgomery
// field, the five-cycle contraction and its verified generator.
#define main original_cube_sign_entry
#include "cube_sign.cpp"
#undef main

struct Height : Net {
  V value(V *T, V *x) const {
    V G[5][10]{}, U = one;
    for (int i = 0; i < 5; ++i) {
      G[i][i + 5] = one;
      for (int j = 0; j < 5; ++j)
        for (int e = 0; e < 12; ++e) {
          int s = C[e][i] * C[e][j];
          if (s)
            G[i][j] = s > 0 ? add(G[i][j], T[e]) : sub(G[i][j], T[e]);
        }
    }
    for (int i = 0; i < 5; ++i) {
      U = mul(U, G[i][i]);
      V z = inverse(G[i][i]);
      for (int j = i; j < 10; j++)
        G[i][j] = mul(G[i][j], z);
      for (int j = 0; j < 5; j++)
        if (j != i) {
          V v = G[j][i];
          for (int k = i; k < 10; k++)
            G[j][k] = sub(G[j][k], mul(v, G[i][k]));
        }
    }
    V H[11][11]{}, B[60];
    assert(!F[11][0] && !F[11][1]);
    for (int i = 0; i < 11; i++) {
      V v[5]{};
      for (int c = 0; c < 5; c++)
        if (C[i][c])
          for (int j = 0; j < 5; j++)
            v[j] =
                C[i][c] > 0 ? add(v[j], G[c][j + 5]) : sub(v[j], G[c][j + 5]);
      for (int j = 0; j < 11; ++j)
        for (int c = 0; c < 5; c++)
          if (C[j][c])
            H[i][j] = C[j][c] > 0 ? add(H[i][j], v[c]) : sub(H[i][j], v[c]);
    }
    for (int f = 0; f < count; ++f) {
      auto [i, j, k, l] = combos[f];
      B[f] = add(mul(H[i][j], H[k][l]),
                 add(mul(H[i][k], H[j][l]), mul(H[i][l], H[j][k])));
    }
    V A[11][2], I[22], arm = mul(T[M[0]], mul(x[0], sub(one, x[0])));
    for (int i = 0; i < 11; i++)
      for (int k = 0; k < 2; k++)
        A[i][k] = field(F[i][k]);
    for (int m = 0; m < 3; m++)
      for (int k = 0; k < 2; k++)
        if (int s = momentum[m][k]) {
          V &v = A[M[m]][k];
          v = s > 0 ? sub(v, x[m]) : add(v, x[m]);
        }
    for (int i = 0; i < 11; i++)
      for (int k = 0; k < 2; k++) {
        V z = A[i][k];
        for (int j = 0; j < 11; j++)
          z = sub(z, mul(H[i][j], mul(T[j], A[j][k])));
        I[2 * i + k] = z;
      }
    // R00-R01 from the two-coordinate Dirichlet form.
    for (int i = 0; i < 11; i++)
      arm = add(arm, mul(mul(T[i], A[i][0]), sub(I[2 * i], I[2 * i + 1])));
    V z = mul(arm, I[2 * M[0] + 1]);
    V w = inverse(z);
    UI check[lanes];
    save(check, mul(z, w));
    for (auto c : check)
      assert(decode(c) == 1);
    return mul(mul(contract(I, B), w), mul(U, mul(U, U)));
  }
};
int main(int argc, char **argv) {
  assert(argc == 3);
  Height net;
  net.init(stoi(argv[1]));
  constexpr int N = 6561 * 216;
  vector<UI> v(N);
  static_assert(N % lanes == 0);
  const int pairs[6][2] = {{1, 1}, {1, 2}, {1, 3}, {2, 1}, {2, 2}, {3, 1}};
  UI ratio[6];
  for (int i = 0; i < 6; i++)
    ratio[i] = encode(pairs[i][1] * invert(pairs[i][0] + pairs[i][1]) % P);
  for (int idx = 0; idx < N; idx += lanes) {
    UI Z[11][lanes], X[3][lanes];
    for (int i = 0; i < lanes; i++) {
      int a = idx + i;
      for (int j = 0; j < 11; j++)
        if (j != net.M[0] && j != net.M[1] && j != net.M[2]) {
          Z[j][i] = encode(1 + a % 3);
          a /= 3;
        }
      for (int m = 0; m < 3; m++) {
        int k = a % 6;
        a /= 6;
        Z[net.M[m]][i] = encode(pairs[k][0] + pairs[k][1]);
        X[m][i] = ratio[k];
      }
      assert(a == 0);
    }
    V T[12], x[3];
    T[11] = net.one;
    for (int j = 0; j < 11; j++)
      T[j] = load(Z[j]);
    for (int j = 0; j < 3; j++)
      x[j] = load(X[j]);
    save(&v[idx], net.value(T, x));
  }
  for (auto &a : v)
    a = decode(a);
  int endian = 1;
  assert(*reinterpret_cast<char *>(&endian));
  ofstream out(argv[2], ios::binary);
  out.write((const char *)v.data(), N * sizeof(UI));
  out.close();
  assert(out.good());
  return 0;
}
