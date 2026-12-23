#include "generic.hpp"

int final_probes(Stream &zero, Stream &one, Stream &data, int goal) {
  constexpr int count = 32, marks = 3;
  data.K.merge();
  auto &K = data.K.layers.front().L;
  int h = data.bases.front().h();
  vector<string> tests = {"111122233", "111112234", "111111244", "111222223",
                          "111122224", "111112333", "112222222", "111111334",
                          "111111235", "111112225", "111111226", "111111145",
                          "111111136", "111111127"};
  vector<Matrix> prev;
  gen.seed(706845);
  int dim = 0, gain = 0;
  for (auto t : tests) {
    Shape g{0, 0, 0, {}};
    for (char c : t)
      g.x.push_back(c - '0');
    assert(g.h() == h + 1);
    vector<Probe> probes;
    for (int j = 0; j < count; j++)
      probes.push_back(random_probe(g, marks));
    auto f = full_plans(g.x);
    Matrix vals(0, count);
    for (Stream *source : {&zero, &one, &data}) {
      assert(source->K.first == 0 && source->K.layers.size() == 1);
      Matrix &basis = source->K.layers.front().L;
      Matrix cur(basis.rows(), count);
      if (vals.rows())
        add_product(cur, basis, 0, vals, 0);
      for (auto &b : source->bases) {
        b.cols.clear();
        b.ids.clear();
        b.bundles.clear();
        b.actions.clear();
        Row key = b.whole();
        if (!f.count(key))
          continue;
        auto perm = generic_perms(b);
        Matrix v(b.desc.size(), count);
        b.tab.resize(2 * (1 << h) + 64);
        int batch = max(2, 64000 / int(perm.size()));
        for (int i = 0; i < int(b.desc.size()); i += batch) {
          b.cols.clear();
          b.ids.clear();
          b.bundles.clear();
          for (int j = i; j < min(int(b.desc.size()), i + batch); j++)
            b.cols.push_back(generic_column(b, perm, b.desc[j]));
          eval_full(b, f.at(key), probes, v, i);
        }
        b.cols.clear();
        b.ids.clear();
        b.bundles.clear();
        b.packed.clear();
        add_product(cur, basis, source->start.at(b), v, 0);
        vector<Column>().swap(b.cols);
        unordered_map<uint64_t, uint32_t>().swap(b.ids);
        vector<Bundle>().swap(b.bundles);
        vector<Lane>().swap(b.packed);
      }
      vals = std::move(cur);
    }
    prev.push_back(std::move(vals));
    dim += count;
    Matrix L(K.rows(), dim);
    int pos = 0;
    for (auto &v : prev) {
      for (int j = 0; j < K.rows(); j++)
        copy_n(v.a[j].begin(), v.n, L.a[j].begin() + pos);
      pos += v.n;
    }
    assert(dim == pos);
    gain = L.rank().size();
    cout << "horizontal " << t << " marks " << marks << " probes " << dim
         << " rank " << gain << endl;
    cerr << "finished " << t << " " << timer() << endl;
    if (gain >= goal)
      break;
  }
  return gain;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  int h = atoi(argv[1]);
  assert(h == 7 || h == 8);
  Stream zero(h, 0, 48, 360), one(h, 10, 1010, 490),
      two(h, 20, 1100, h == 8 ? 560 : 480);
  for (Stream *t : {&zero, &one, &two}) {
    if (h == 8)
      t->read("incoming.log");
    t->margin = 32;
    t->limitrow = 16800;
  }
  zero.limitrow = 20500;
  zero.run();
  one.attach(zero);
  gen.seed(6619347);
  one.run();
  if (h == 8) {
    two.margin = 40;
    two.limitrow = 13200;
  }
  two.attach(one);
  gen.seed(9148667);
  two.run();
  int rank = zero.got + one.got + two.got;
  if (h == 8) {
    assert(two.target == 155542 - 32166 - zero.got - one.got);
    rank += final_probes(zero, one, two, two.target - two.got);
    cout << "bracket " << h << " rank " << rank << endl;
  } else {
    assert(rank == 32166);
  }
}
