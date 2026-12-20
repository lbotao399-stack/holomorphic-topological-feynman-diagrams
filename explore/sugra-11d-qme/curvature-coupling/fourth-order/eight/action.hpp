#pragma once
// Exact unit-coupling differential on eight-slot seeds over F_251.
// Seed columns are polarized over all vector/form permutations.
// Build with C++17 and run with a seed file as argv[1], tests on stdin.
#ifdef NDEBUG
#error "Assertions are required."
#endif
#include "waves.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
using namespace waves;
using namespace std;
inline int get(Word w, int i) { return int((w >> (4 * i)) & 15); }
inline int pop(unsigned i) { return __builtin_popcount(i); }
struct Moves {
  int n = 0;
  struct Move {
    Word change;
    int value;
  };
  Move list[5];
  void add(int k, int before, int after, int value) {
    if (value) {
      assert(n < 5);
      list[n++] = {Word(before ^ after) << (4 * k), value};
    }
  }
};
// Accumulate only states reachable by the ten ordered constant-form insertions.
struct Terms {
  struct Item {
    Word w;
    int a;
  };
  vector<Item> terms;
  vector<uint32_t> index;
  Terms() : index(1 << 14) {}
  void clear() {
    fill(index.begin(), index.end(), 0);
    terms.clear();
  }
  void resize() {
    index.assign(index.size() * 2, 0);
    for (int i = 0; i < int(terms.size()); i++) {
      size_t ix = (terms[i].w * 2654435761u) >>
                  (32 - __builtin_ctz((unsigned)index.size()));
      while (index[ix])
        ix = (ix + 1) & (index.size() - 1);
      index[ix] = i + 1;
    }
  }
  inline void inc(Word w, int a) {
    if (terms.size() * 2 >= index.size())
      resize();
    size_t ix =
        (w * 2654435761u) >> (32 - __builtin_ctz((unsigned)index.size()));
    while (index[ix]) {
      auto &t = terms[index[ix] - 1];
      if (t.w == w) {
        t.a += a;
        return;
      }
      ix = (ix + 1) & (index.size() - 1);
    }
    terms.push_back({w, a});
    index[ix] = terms.size();
  }
};
// Lexicographic action on polarized tests. A vector carries odd parity.
struct ConstantAction {
  Terms box[2];
  Terms &run(const Piece &pp, int lo, int hi) {
    box[0].clear();
    for (auto [w, a] : pp.expand())
      box[0].inc(w, a);
    int row = 0;
    for (int i = 0; i < 5; i++)
      for (int j = i + 1; j < 5; j++, row++) {
        const int left = 9 - row;
        Moves op[8][10]{};
        for (int k = 0; k < 8; k++) {
          op[k][i].add(k, i, 5 + j, -1);
          op[k][j].add(k, j, 5 + i, 1);
          for (int l = 0; l < 5; l++)
            if (pp.p[k][l])
              for (int c = 0; c < 5; c++) {
                int h = 10 - i - j - l - c;
                if (h < 0 || h > 4)
                  continue;
                int e = orientation({h, i, j, l, c});
                op[k][5 + c].add(k, 5 + c, h, e * pp.p[k][l]);
              }
        }
        auto &prev = box[row % 2], &next = box[(row + 1) % 2];
        next.clear();
        for (auto [w, coef] : prev.terms)
          if (int a = mod(coef)) {
            // Each nibble is 0 through 9. Adding 3 in every nibble
            // sets the high bit exactly in potential slots.
            int n = pop((w + 0x33333333u) & 0x88888888u);
            for (int k = 0; k < 8; k++) {
              int c = get(w, k);
              auto &moves = op[k][c];
              if ((c < 5 ? n + 1 : n - 1) <= left + hi &&
                  (c < 5 ? n + 1 : n - 1) >= lo - left)
                for (int l = 0; l < moves.n; l++)
                  next.inc(w ^ moves.list[l].change, a * moves.list[l].value);
              if (c < 5)
                a = -a;
            }
          }
      }
    return box[0];
  }
};
