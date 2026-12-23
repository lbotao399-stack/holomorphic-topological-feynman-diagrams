#include "stage.hpp"
int main(int argc, char **argv) {
  assert(argc == 2);
  int h = atoi(argv[1]);
  Stream s(h, 3);
  vector<Group> plan;
  if (h == 7) {
    plan = {{6, 8, "-", 1056, 0},
            {5, 5, "113", 768, 7800},
            {5, 5, "122", 384, 11000},
            {4, 4, "112", 224, 12400},
            {3, 3, "111", 224, 5500}};
  } else if (h == 8) {
    plan = {{6, 7, "-", 1750, 0},
            {5, 5, "113", 1550, 15500},
            {5, 5, "122", 960, 20100},
            {4, 4, "112", 416, 38200},
            {3, 3, "111", 0, 20450}};
  } else
    abort();
  for (auto g : plan)
    s.push(g);
}
