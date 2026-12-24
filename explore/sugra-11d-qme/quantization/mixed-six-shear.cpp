// Symmetric polynomials in the remaining commuting frequencies.
// The translation-string basis is e_0^r on a primitive of frequency s.
#include "mixed-six-rank.hpp"
#include <map>

using Slot = pair<int, int>; // p power, u power
using Cells = vector<Slot>;
struct Comparison {
    int n, d, lambda2, u;
    vector<pair<int,Cells>> source;
    map<tuple<int,int,Cells>,int> target;
    vector<Col> rows;
    void collect(Cells &w, int r, int h, int l) {
        int cnt = n - int(w.size());
        if (cnt == 0) {
            if (!h && !l)
                source.push_back({r, w});
            return;
        }
        for (int v = (cnt == 1 ? h : 0); v <= h/cnt; ++v) {
            for (int t = (cnt == 1 ? l : 0); t <= l; ++t) {
                Slot x = {v,t};
                if (!w.empty() && w.back() > x)
                    continue;
                w.push_back(x);
                collect(w,r,h-v,l-t);
                w.pop_back();
            }
        }
    }
    void add(int i, int a, int r, Cells w, int c) {
        if (!c) return;
        assert(r>=0);
        sort(w.begin(),w.end());
        auto [pos,fresh] = target.emplace(make_tuple(a,r,w),rows.size());
        if (fresh) rows.emplace_back();
        rows[pos->second].emplace_back(i,c%p);
    }
    void compute() {
        Cells w;
        for (int r=d;r>=0;r--) collect(w,r,d-r,u);
        assert(source.size()<(1<<22));
        for (int i=0;i<int(source.size());i++) {
            auto [r,x]=source[i];
            add(i,-2,r-1,x,-r*(lambda2-r+1));
            add(i,-3,r-2,x,r*(r-1)*(3*lambda2-2*r+4));
            for (int j=0;j<n;j++) {
                auto [v,t]=x[j];
                if (!v) continue;
                Cells y=x;
                y[j].first--;
                add(i,-2,r,y,-v*(v+t+2));
                y[j].first--;
                add(i,-3,r,y,-v*(v-1)*(2*v+5+3*t));
                y=x; y[j].second++;
                int c=1;
                for (int l=1;l<=v;l++) {
                    c=c*(v-l+1)%p;
                    y[j].first--;
                    add(i,l,r,y,c);
                }
            }
        }
        stable_sort(rows.begin(),rows.end(),[](const Col &a,const Col &b){return a.size()<b.size();});
        Rank rank(source.size());
        for(auto &r: rows) {
            rank.add(r);
            if(rank.count==int(source.size())) break;
        }
        cout << n << ' ' << d << ' ' << u << ' ' << lambda2 << ' ' << source.size() << ' ' << rows.size() << ' ' << rank.count << ' ' << source.size()-rank.count << endl;
    }
};
int main() {
    init_inv();
    int k, m, b, s;
    while (cin>>k>>m>>b>>s) {
        int n=m-k, d=8-b-s, u=2*k-4+b-n, lambda2=2*(m+6-s)-b;
        assert(n>=1&&n<10&&d>=0&&u>=0);
        assert(lambda2==2*d+3*n+u);
        cout << k << ' ' << m << ' ' << b << ' ' << s << ' ';
        Comparison c{n,d,lambda2,u,{}, {}, {}};
        c.compute();
    }
}
