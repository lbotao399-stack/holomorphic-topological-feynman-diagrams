#include "stage.hpp"
int main(int argc, char **argv) {
  assert(argc == 2 || argc == 3);
  int h = atoi(argv[1]);
  assert(h == 7 || h == 8);
  Stream a(h, 32);
  if (h == 7)
    a.push({5, 15, "-", 0, 0, "", 2}, argc > 2);
  else
    for (Group g : vector<Group>{{11, 15, "-", 2800, 0, "", 2},
                                 {10, 10, "-", 1600, 18200, "", 2},
                                 {9, 9, "-", 900, 16300, "", 2},
                                 {8, 8, "-", 600, 10800, "", 2},
                                 {5, 7, "-", 0, 4700, "", 2}})
      a.push(g, argc > 2);
}
