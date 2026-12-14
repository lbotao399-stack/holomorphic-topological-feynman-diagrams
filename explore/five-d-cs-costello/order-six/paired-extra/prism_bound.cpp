#include "../cartan/riesz.cpp"

int main(int argc, char **argv) {
  using namespace riesz;
  assert(argc == 2);
  init(argv[1]);
  int edge[15][2];
  for (auto &e : edge)
    assert(scanf("%d%d", &e[0], &e[1]) == 2);
  for (int row = 0; row < 41; row++) {
    Matrix A = {};
    int price = -low[q], sum = 0;
    for (auto &e : edge) {
      int i;
      assert(scanf("%d", &i) == 1 && 1 <= i && i <= 7);
      int a = scale * i;
      A[e[0]][e[1]] = A[e[1]][e[0]] = a;
      price += high[a];
      sum += a;
    }
    assert(sum == 6 * q);
    Guess trial(A, 40);
    int p = estimate(A, 7, false, &trial, true);
    if (p == fail)
      p = estimate(A, 7, true);
    assert(p != fail);
    int y = price + p;
    int r = (y % N + N) % N;
    printf("%llu %d\n", (unsigned long long)mantissa[r], (y - r) / N - 48);
  }
}
