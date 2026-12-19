// Alternation of products of traces at integral conserving momenta.
// On each trace the column index of one matrix unit must equal
// the row index of the next. Cartan inputs use one diagonal entry.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

using namespace std;
using ll = long long;
constexpr int M = 13;
int P = 1009, colours = 3;
bool exact;
struct Point {
    int a[M], b[M], p[M][4];
    int det[65536] = {};
    void read(int n) {
        int sum[4] = {};
        for (int i=0; i<n; ++i) {
            cin>>a[i]>>b[i];
            assert(cin && a[i]>=0 && a[i]<colours && b[i]>=0 && b[i]<colours);
            for(int j=0;j<4;++j) {
                cin>>p[i][j];
                assert(cin && abs(p[i][j])<=(exact?10:100));
                sum[j]+=p[i][j];
            }
        }
        for(int j:sum) assert(j==0);
        for(int i=0;i<n;++i)
        for(int j=0;j<i;++j)
        for(int k=0;k<j;++k)
        for(int l=0;l<k;++l) {
            int d=0;
            int q[4]={l,k,j,i};
            do {
                int t=1;
                for(int r=0;r<4;++r) {
                    t=t*p[q[r]][r];
                    if(!exact) t%=P;
                    for(int s=0;s<r;++s) if(q[s]>q[r]) t=-t;
                }
                d+=t;
            } while(next_permutation(q,q+4));
            do {
                int t=exact?d:d%P;
                if(exact) assert(abs(t)<=512);
                for(int r=0;r<4;++r)
                for(int s=0;s<r;++s) if(q[s]>q[r]) t=-t;
                det[q[0]|q[1]<<4|q[2]<<8|q[3]<<12]=t;
            } while(next_permutation(q,q+4));
        }
    }
};

struct Term {
    int row, scale, vol[4][4];
    ll eval(const int* order,const int* det,int k) const {
        ll d=1;
        for (int j=0;j<k;++j) {
            auto v = vol[j];
            int x=det[order[v[0]] | order[v[1]]<<4 | order[v[2]]<<8 | order[v[3]]<<12];
            if(!x) return 0;
            d*=x;
        }
        return d;
    }
};

struct Test {
    const Point& pt;
    const vector<int>& sizes;
    const vector<Term>& terms;
    vector<__int128>& out;
    int n,k,charge;
    int ord[M]={}, start[M]={},end[M]={}, rev[M]={};
    int orient=1;

    void fill_mask(int pos, int next, int first, int left, int weight) {
        if(pos==n) {
            for(int i=0;i<n;++i) rev[i]=ord[start[i]+end[i]-i];
            for (const Term& w:terms) {
                ll y=w.eval(ord,pt.det,k);
                if (charge) y+=ll(charge*orient)*w.eval(rev,pt.det,k);
                out[w.row]+=weight*w.scale*y;
            }
            return;
        }
        for(int available=left;available;available&=available-1) {
            int slot=__builtin_ctz(available);
            int t=weight;
            if(__builtin_parity(left&((1<<slot)-1))) t=-t;
            ord[pos]=slot;
            bool diag=pt.a[slot]==pt.b[slot];
            int lo=diag?0:pt.a[slot], hi=diag?colours-1:pt.a[slot];
            for(int i=lo;i<=hi;++i) {
                if(next!=-1 && next!=i) continue;
                int j=diag?i:pt.b[slot];
                int h=(first==-1?i:first);
                bool cut=pos==end[pos];
                if(cut && j!=h) continue;
                int val=diag?(i==pt.a[slot]?colours-1:-1):1;
                fill_mask(pos+1,cut?-1:j,cut?-1:h,left^(1<<slot),t*val);
            }
        }
    }
    void run() {
        int j=0;
        orient=n%2?-1:1;
        for (auto l:sizes) {
            if((l*(l-1)/2)%2) orient=-orient;
            for(int i=0;i<l;++i) {
                start[j+i]=j;
                end[j+i]=j+l-1;
            }
            j+=l;
        }
        assert(j==n);
        fill_mask(0,-1,-1,(1<<n)-1,1);
    }
};

int main(int argc, char** argv) {
    exact = argc==2 && string(argv[1])=="--exact";
    if(argc==2 && string(argv[1])=="--sl2") colours=2;
    assert(argc==1 || exact || colours==2);
    int n,k,charge,r,ns,nt;
    cin>>n>>k>>charge>>r>>ns>>nt;
    assert(cin && n>=4 && n<=M && k>=2 && k<=4);
    if(k==4) {
        assert(!exact);
        P=19;
    }
    assert(abs(charge)<=1 && r>=1 && ns>=1 && nt>=1);
    map<vector<int>,vector<Term>> cases;
    for(int a=0;a<nt;++a) {
        int l;
        Term t{};
        cin>>t.row>>t.scale>>l;
        assert(cin && t.row>=0 && t.row<r && abs(t.scale)==1 && l>0 && l<=n/2);
        vector<int> sizes(l);
        int s=0;
        for(int& x:sizes) {
            cin>>x;
            assert(x>=2);
            s+=x;
        }
        assert(s==n);
        for(int j=0;j<k;++j)
        for(int h=0;h<4;++h) {
            int& x=t.vol[j][h];
            cin>>x;
            assert(cin && 0<=x && x<n);
        }
        cases[sizes].push_back(t);
    }
    Point pt;
    for(int a=0;a<ns;++a) {
        pt.read(n);
        vector<__int128> out(r);
        for(auto& entry:cases) {
            Test x{pt,entry.first,entry.second,out,n,k,charge};
            x.run();
        }
        for(auto y:out) {
            if (exact) {
                assert(y>=numeric_limits<ll>::min() && y<=numeric_limits<ll>::max());
                cout<<ll(y)<<' ';
            } else cout<<int((y%P+P)%P)<<' ';
        }
        cout<<'\n';
    }
    string extra;
    assert(!(cin>>extra));
}
