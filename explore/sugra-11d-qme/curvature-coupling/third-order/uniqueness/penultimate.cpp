// One incoming differential, with the two odd slots explicitly alternated.
// Input validation and exact modular elimination are in penultimate.py.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
constexpr int prime = 104729;

struct Jet {
    int i, j, k, value;
};

int volume(int a, int b, int c, int d, int e) {
    const int labels[] = {a,b,c,d,e};
    int s = 1;
    for (int i=0; i<5; ++i) {
        for (int j=0; j<i; ++j) {
            if (labels[i] == labels[j]) return 0;
            if (labels[i] < labels[j]) s = -s;
        }
    }
    return s;
}

struct Sample {
    int mark;
    vector<Jet> form, bracket, vector_jet;

    void load() {
        int u, v, w, n;
        cin >> mark >> u >> v >> w >> n;
        assert(u!=v && u!=w && 0<n && n<=12);
        vector_jet.push_back({u,v,w,1});
        if (v!=w) vector_jet.push_back({u,w,v,1});
        for (int i=0; i<n; ++i) {
            int j,a,b,x;
            cin >> j >> a >> b >> x;
            assert(a!=b && 0<x && x<=13);
            form.push_back({j,a,b,x});
            form.push_back({j,b,a,-x});
        }
        for (int i=0; i<5; ++i) for (int j=0; j<5; ++j) for (int k=0; k<5; ++k) {
            int z = 0;
            for (auto &a: form) if (a.i==j && a.j<a.k)
                for (auto &b: form) if (b.i==k && b.j<b.k)
                    z += a.value*b.value*volume(i,a.j,a.k,b.j,b.k);
            if (z) bracket.push_back({i,j,k,z});
        }
    }
};

struct Triple { int x,y,z; };

template<int E> struct Evaluation {
    // Indices 0..E-1 are alternating slots. E and E+1 are the two
    // upper indices. With five volumes, E+2 is the mark.
    int mask[10] = {};
    static constexpr int length = E==5 ? 10 : 13;
    Triple labels[length];
    const Sample *sample;

    inline int append_sign(int i, int v) const {
        if (i>=E) return mask[i]==(1<<v);
        if ((mask[i]>>v)&1) return 0;
        return __builtin_parity(mask[i]>>v) ? -1 : 1;
    }

    int evaluate_forms(int r) {
        if (r==length) return 1;
        const auto [x,y,z] = labels[r];
        const int u=mask[x], v=mask[y], w=mask[z];
        long long total = 0;
        for (const auto &a: sample->form) {
            if (y==z && a.j>a.k) continue;
            const int sign1 = append_sign(x,a.i);
            if (!sign1) continue;
            mask[x] |= 1<<a.i;
            const int sign2 = append_sign(y,a.j);
            if (sign2) {
                mask[y] |= 1<<a.j;
                const int sign3 = append_sign(z,a.k);
                if (sign3) {
                    mask[z] |= 1<<a.k;
                    total += sign1*sign2*sign3*a.value*evaluate_forms(r+1);
                    if (z!=y) mask[z]=w;
                }
                mask[y]=v;
            }
            mask[x]=u;
        }
        // Reversing the two skew indices changes both signs.
        return total*(1+(y==z)) % prime;
    }

    long long place(const vector<Jet>& first, const vector<Jet>& second) {
        long long t=0;
        for (const auto &u: first) for (const auto &v: second) {
            mask[E]=1<<u.i;
            mask[E+1]=1<<v.i;
            if (E==5) mask[E+2]=1<<sample->mark;
            int s=1;
            for (auto [idx,d]: {pair{labels[0].y,u.j},pair{labels[0].z,u.k},
                                pair{labels[1].y,v.j},pair{labels[1].z,v.k}}) {
                s *= append_sign(idx,d);
                if (!s) break;
                mask[idx] |= 1<<d;
            }
            if (s) t += (long long)s*u.value*v.value*evaluate_forms(2);
            fill(mask,mask+E,0);
        }
        return t;
    }

    void run(int n) {
        vector<Sample> tests(n);
        for (auto &t: tests) t.load();
        for (int i=0; i<n; ++i) {
            for (auto &r: labels) cin >> r.x >> r.y >> r.z;
            assert(cin);
            for (const auto &t: tests) {
                sample=&t;
                auto a=place(t.bracket,t.vector_jet);
                auto b=place(t.vector_jet,t.bracket);
                cout << ((a-b)%prime+prime)%prime << " ";
            }
            cout << '\n';
        }
    }
};

int main() {
    int e,n;
    cin >> e >> n;
    assert((e==5 || e==7) && n>0 && n<=220);
    if (e==5) Evaluation<5>{}.run(n);
    else Evaluation<7>{}.run(n);
}
