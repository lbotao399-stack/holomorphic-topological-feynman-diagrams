#pragma once
#include "../bracket/archive.hpp"
#include "../bracket/literal.hpp"
// In a scalar column increase the order in one slot and place the
// corresponding first momentum component in the free four-index factor.
// Use the alternating assignments of the raised profile before sorting.

struct Lifted {
  struct Job {
    int offset;
    unique_ptr<Basis> b;
  };
  vector<Job> jobs;
  Lifted(const Shape &g, const Archive &scalar) {
    assert(MARK == 1 && g.h() == 9 && !g.r && (g.p == 1 || g.p == 2) &&
           g.p + g.q <= 2);
    for (auto &src : scalar.bases) {
      vector<pair<int, Shape>> ups;
      for (int j = 0; j < 9; j++) {
        Shape u = src;
        u.x[j]++;
        if (u.whole() == g.whole())
          ups.emplace_back(j, u);
      }
      if (ups.empty())
        continue;
      auto c = make_unique<Basis>(static_cast<const Shape &>(src));
      c->actions.clear();
      Row slots;
      for (int k = 0; k < int(c->forms.size()); k++)
        if (c->forms[k].mark < 0)
          slots.push_back(k);
      vector<vector<pair<int, vector<Perm>>>> terms(slots.size());
      for (int k = 0; k < int(slots.size()); k++)
        for (auto &[j, u] : ups) {
          auto moves = c->forms[slots[k]].perms(u, g);
          if (!moves.empty())
            terms[k].emplace_back(j, std::move(moves));
        }
      bool any = false;
      for (auto d : src.desc) {
        int k = d.pat;
        assert(k >= 0 && k < int(slots.size()) && !d.masks[3 + g.p]);
        d.pat = slots[k];
        auto &out = c->cols.emplace_back();
        for (auto &[j, moves] : terms[k]) {
          d.masks[3 + g.p] = 1 << j;
          auto v = c->expand(d, moves);
          out.insert(out.end(), v.begin(), v.end());
        }
        any |= !out.empty();
      }
      if (any) {
        c->ids.clear();
        jobs.push_back({scalar.start.at(src), std::move(c)});
      }
    }
  }
  Matrix apply(const Matrix &K, const vector<Waves> &w) {
    int n = w.size();
    Matrix R(K.rows(), n);
    int mult[W];
    fill(mult, mult + W, 1);
    for (auto &job : jobs) {
      Matrix M(job.b->cols.size(), n);
      for (int i = 0; i < n; i += W) {
        int len = min(W, n - i);
        for (int j = 0; j < len; j++)
          job.b->load(w[i + j], j);
        job.b->eval(1, mult, M, 0, i, len);
      }
      add_product(R, K, job.offset, M, 0);
    }
    return R;
  }
};

void check_gradient(string file, int sec) {
  // Here the unused singleton mask is empty. Its determinant in
  // literal.hpp equals one. Restore the gradient on the target side.
  Archive s;
  s.read(file);
  int n = 0;
  erase_if(s.bases, [&](const auto &b) {
    auto v = b.whole();
    int m = 1, f = 1;
    for (int i = 1; i < 9; i++) {
      m = v[i] == v[i - 1] ? m + 1 : 1;
      f *= m;
    }
    return f > 1400 || b.desc.empty();
  });
  for (auto &b : s.bases) {
    s.start[b] = n++;
    b.desc.resize(1);
  }
  Matrix eye(n, n);
  for (int i = 0; i < n; i++)
    eye.a[i][i] = 1;
  int tested = 0, nonzero = 0, vertical = 0;
  for (auto &[g, z] : dims(sec))
    if (g.h() == 9) {
      Lifted op(g, s);
      if (op.jobs.empty())
        continue;
      vector<Waves> w{sample(g), sample(g)};
      Matrix X = op.apply(eye, w);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < 2; j++) {
          auto &b = s.bases[i];
          Descriptor d = b.desc[0];
          int id = d.pat;
          for (int k = 0; k < int(b.forms.size()); k++)
            if (b.forms[k].mark < 0 && id-- == 0) {
              d.pat = k;
              break;
            }
          assert(id == -1 && d.masks[3 + g.p] == 0);
          Waves x = vectors(g, w[j]);
          int a = 0, hits = 0;
          for (int t = 0; t < 9; t++)
            if (g.x[t] > 1) {
              Row orders = g.x;
              orders[t]--;
              if (!is_permutation(orders.begin(), orders.end(), b.x.begin()))
                continue;
              int term = literal(b, d, orders, w[j], x);
              hits++;
              a = md(a + term * w[j][t][0]);
              vertical += !!term && t >= g.n();
            }
          assert(a == X.a[i][j]);
          tested += !!hits;
          nonzero += !!a;
        }
    }
  assert(tested && nonzero && vertical);
  if (sec == 10)
    assert(tested == 222 && nonzero == 121 && vertical == 32);
  cout << "checked " << tested << " nonzero " << nonzero << " vertical "
       << vertical << endl;
}
