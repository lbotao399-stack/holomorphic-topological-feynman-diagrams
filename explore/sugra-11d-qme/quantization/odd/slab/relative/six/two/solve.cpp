#include "../three/stage.hpp"
#ifdef NDEBUG
#error "Enable assertions"
#endif

int main(int argc, char **argv) {
  assert(argc == 2);
  int h = atoi(argv[1]);
  Stream s(h, 2);
  if (h == 7) {
    for (Group g : vector<Group>{{4, 7, "-", 640, 0},
                                 {3, 3, "-", 320, 16000},
                                 {2, 2, "-", 0, 11000}})
      s.push(g);
    assert(s.got == 40534);
  } else {
    assert(h == 8);
    for (Group g : vector<Group>{
             {4, 5, "-", 176, 0}, {3, 3, "-", 72, -1}, {2, 2, "-", 0, -2}})
      s.push(g);
    assert(s.got == 75205);
  }
}
