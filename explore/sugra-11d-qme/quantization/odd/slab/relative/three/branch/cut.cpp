#include "incoming.hpp"
int main() {
  Stream s(7, 210, 4500, 400);
  erase_if(s.all, [](auto &v) { return v.first.x[v.first.n()] < 5; });
  s.run();
}
