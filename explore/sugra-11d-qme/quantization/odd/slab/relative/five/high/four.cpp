#include "../../six/three/stage.hpp"
#ifdef NDEBUG
#error "Assertions are required"
#endif
int main(int argc, char **argv) {
  assert(argc == 2);
  int h = atoi(argv[1]);
  assert(h == 7 || h == 8);
  Stream s(h, 4, 5);
  if (h == 7) {
    s.push({4, 10, "-", 0, 8500});
    return 0;
  }
  for (auto g : vector<Group>{{8, 9, "-", 300, 0},
                              {7, 7, "-", 200, 13000},
                              {6, 6, "-", 180, 12000},
                              {5, 5, "-", 150, 6150},
                              {4, 4, "-", 0, 1600}})
    s.push(g);
}
