// Directed bounds for a stream of signed triples. The builder first
// supplies the Gaussian trial routines through verify(), excluding main().
#include "riesz.cpp"
#include <limits>
int cube[12][2];

void setup(const char *path) {
  std::ifstream in(path);
  int n;
  in >> n;
  assert(n == 384 || n == 336);
  bases.resize(n);
  for (auto &s : bases)
    for (int &i : s)
      in >> i;
  for (auto &r : C)
    for (int &i : r)
      in >> i;
  for (auto &e : cube)
    in >> e[0] >> e[1];
  in >> scale_num >> scale_den;
  assert(in);
  upper[-bottom] = U(1) << 24;
  for (int i = -bottom + 1; i <= top - bottom; ++i)
    upper[i] =
        (W(upper[i - 1]) * (2 * shift + 1) + (2 * shift - 2)) / (2 * shift - 1);
  for (int i = -bottom - 1; i >= 0; --i)
    upper[i] = (upper[i + 1] * shift + shift) / (shift + 1);
  assert(upper[top - bottom] < (U(1) << 53));
}

mpz_class cap(int (&a)[12], Trial &t, int mode) {
  using namespace riesz;
  Matrix g = {}, L = {};
  int x = -low[q], sum = 0;
  for (int i = 0; i < 12; i++) {
    auto [u, v] = cube[i];
    assert(u < v && v < 6);
    assert(2 <= a[i] && a[i] < 15);
    sum += a[i];
    int h = scale * a[i] / 2;
    L[u][v] = L[v][u] = h;
    x += high[h];
    g[u][v] = g[v][u] = max(1, t.t[i]) * 256;
  }
  assert(sum == 75);
  g[0][6] = g[6][0] = 1;
  Guess y(g, 0);
  int b = estimate(L, 6, false, &y, mode == 2);
  if (b == fail || mode > 0)
    b = min(b, estimate(L, 6, false, nullptr, false));
  if (b == fail)
    b = estimate(L, 6, true);
  assert(b != fail);
  int z = x + b;
  int r = (z % N + N) % N;
  int s = (z - r) / N + 112 - 48;
  mpz_class val = mantissa[r];
  if (s >= 0)
    val <<= s;
  else {
    val -= 1;
    val >>= -s;
    val += 1;
  }
  return val;
}

// Use arbitrary integer directions on the three coefficients.
using Direction = std::array<int, 3>;
struct Total {
  mpz_class posLo, negLo, posHi, negHi;
  void add(const mpz_class &lo, const mpz_class &hi, __int128 c) {
    if (!c)
      return;
    W a = c < 0 ? -c : c;
    mpz_class v = U(a >> 64);
    v <<= 64;
    v += U(a);
    (c < 0 ? negLo : posLo) += lo * v;
    (c < 0 ? negHi : posHi) += hi * v;
  }
};
int main(int argc, char **argv) {
  assert(argc == 6 && sizeof(U) == 8 && sizeof(I) == 8);
  std::ios::sync_with_stdio(false);
  setup(argv[1]);
  riesz::init(argv[2]);
  int d = atoi(argv[3]), step = atoi(argv[4]), mode = atoi(argv[5]);
  assert(0 <= d && d < 12 && step > 0 && 0 <= mode && mode <= 3);
  std::ifstream f(std::string(argv[1]) + ".probes");
  std::vector<Direction> direction;
  Direction v;
  while (f >> v[0] >> v[1] >> v[2])
    direction.push_back(v);
  assert(f.eof() && !direction.empty());
  std::vector<Total> sums(direction.size());
  I row[4];
  U num = 0, used = 0, lost = 0;
  while (std::cin.read((char *)row, 32)) {
    U key = row[0];
    num++;
    if (step != 1 && (key * U(0x9e3779b97f4a7c15)) % step)
      continue;
    ++used;
    int a[12];
    for (int i = 0; i < 12; i++) {
      a[i] = 2 + 2 * (key & 15) + (i == d);
      assert(a[i] <= 13);
      key >>= 4;
    }
    assert(!key);
    Trial t{};
    mpz_class lo;
    if (!propose(a, t) || !verify(a, 1, t, lo))
      lost++;
    int m = mode;
    if (mode == 3)
      m = (__int128(row[1]) + 25 * __int128(row[2]) + 625 * __int128(row[3]) > 0
               ? 2
               : 0);
    mpz_class hi = cap(a, t, m);
    assert(0 <= lo && lo < hi);
    for (size_t j = 0; j < direction.size(); j++) {
      __int128 coeff = 0;
      for (int k = 0; k < 3; k++)
        coeff += __int128(direction[j][k]) * row[k + 1];
      sums[j].add(lo, hi, coeff);
    }
    if (used % 250000 == 0)
      std::cerr << used << '\n';
  }
  assert(std::cin.eof() && std::cin.gcount() == 0);
  std::cout << num << " " << used << " " << lost << "\n";
  for (auto &t : sums)
    std::cout << t.posLo << " " << t.negLo << " " << t.posHi << " " << t.negHi
              << "\n";
}
