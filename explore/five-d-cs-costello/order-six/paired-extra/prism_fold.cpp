#include "../cartan/riesz.cpp"

int main(int argc, char **argv) {
  using namespace riesz;
  assert(argc == 2);
  init(argv[1]);
  int edge[9][2], count;
  for (auto &e : edge)
    assert(scanf("%d%d", &e[0], &e[1]) == 2);
  assert(scanf("%d", &count) == 1);
  for (int row = 0; row < count; row++) {
    Matrix A = {};
    int price = -low[q], sum = 0;
    for (auto &e : edge) {
      int i;
      assert(scanf("%d", &i) == 1 && 0 < i && i < 15);
      int a = scale * i / 2;
      A[e[0]][e[1]] = A[e[1]][e[0]] = a;
      price += high[a];
      sum += a;
    }
    assert(sum == 4 * q);
    // The electrical heuristic expects seven vertices. Pendant
    // edges keep it connected and do not enter the integral.
    Matrix H = A;
    H[0][5] = H[5][0] = H[0][6] = H[6][0] = q / 2;
    Guess trial(H, 40);
    int p = estimate(A, 5, false, &trial, true);
    p = min(p, estimate(A, 5, false, nullptr, true));
    if (p == fail)
      p = estimate(A, 5, true);
    assert(p != fail);
    int y = price + p;
    int r = (y % N + N) % N;
    printf("%llu %d\n", (unsigned long long)mantissa[r], (y - r) / N - 48);
  }
}
