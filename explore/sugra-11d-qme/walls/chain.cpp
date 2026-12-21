#include "operators.hpp"

std::array<int, modes + 1> check(bool vector_input, int count,
                                 bool transpose = false) {
  std::array<int, modes + 1> first{};
  std::mt19937 gen(811);
  auto draw = [&]() {
    Row r;
    for (int &x : r)
      x = int(gen() % 19) - 9;
    return r;
  };
  Row p = draw();
  const Row j = draw();

  std::vector<Wave> waves;
  for (int s = 0; s < count; ++s)
    waves.push_back({draw(), draw()});
  int end = 1 << count;
  if (transpose) {
    p = momentum(p, waves, end - 1);
    for (int &x : p)
      x = -x;
    auto dual = chain({p, {1, 0, 0, 0, 0}}, waves);
    first[count] = dot(j, dual.back());
    return first;
  }
  std::cout << (vector_input ? "vector" : "form") << " input\n";
  auto data = chain({p, vector_input ? Row{p[1], -p[0], 0, 0, 0} : j}, waves,
                    vector_input);
  for (int k = 1; k <= count; ++k) {
    const int mask = (1 << k) - 1;
    const Row &in = data[mask];
    if ((k % 2) && !vector_input) {
      first[__builtin_popcount(unsigned(mask))] = in[0];
      if (mask == end - 1)
        assert(in == Row{});
      else
        assert(in[0] != 0);
      std::cout << __builtin_popcount(unsigned(mask)) << " b:";
      for (int x : in)
        std::cout << ' ' << x;
      std::cout << '\n';
    }

    if (k >= 18 && bool(k % 2) == vector_input) {
      Matrix d = Wave{momentum(p, waves, mask), in}.form();
      assert(reduce(d[0][1]) != 0);
      std::cout << __builtin_popcount(unsigned(mask))
                << " b, output form 12: " << reduce(d[0][1]) << '\n';
    }
  }
  return first;
}

int main() {
  auto forward = check(false, modes);
  for (int k = 1; k < modes; k += 2) {
    auto reverse = check(false, k, true);
    assert(forward[k] == reverse[k]);
  }
  std::cout << "balanced pairings: 9 transposes agree\n";
  check(true, modes);
}
