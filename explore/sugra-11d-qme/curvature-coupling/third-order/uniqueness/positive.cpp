// Replay the two minors in positive.md. All input validation is local.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>

using namespace std;
constexpr int prime = 1009;
struct Point {
    int p,q,u,v,a,b,c,d;
    vector<pair<int,int>> rows;
    void load(int k) {
        cin >> p >> q >> u >> v >> a >> b >> c >> d;
        for (int x : {p,q,u,v,a,b,c,d}) assert(x>=0 && x<5);
        assert(p!=u && q!=v && a!=b && c!=d);
        for (int j=0;j<8+k;++j) {
            int x,y;
            cin >> x >> y;
            assert(cin && 0<=x && x<5 && 0<=y && y<5 && x!=y);
            rows.emplace_back(x,y);
        }
    }
};

struct Triple { int x,y,z; };
struct Word {
    int x,y;
    Triple form[12];
    void load(int k) {
        cin >> x >> y;
        int count[12]={};
        if (k==2) {
            assert(x>=0 && x<10 && y>=0 && y<10 && x!=y);
            ++count[x];
            ++count[y];
        }
        for (int i=0;i<9+k;++i) {
            auto& t=form[i];
            cin >> t.x >> t.y >> t.z;
            assert(cin && t.x!=t.y && t.x!=t.z);
            for (int j:{t.x,t.y,t.z}) {
                assert(j>=0 && j<9+k);
                ++count[j];
            }
        }
        for (int i=0;i<9+k;++i) assert(count[i]==(i<6 ? 5 : 1));
    }
};

struct Element { int p,q,count; };
struct Eval {
    const Word& word;
    int k, used=0;
    int h[12]={};
    Element elements[12];
    // Append a lower index. Volume masks remember the previous digits.
    // An upper label instead has a prescribed digit, with no mask change.
    inline int put(int i,int j) {
        if (i>=6) return h[i]==j;
        if (h[i] & (1<<j)) return 0;
        h[i]|=1<<j;
        return __builtin_parity(h[i]>>(j+1)) ? -1:1;
    }
    int product(int i) {
        if (i==9+k) return 1;
        auto [x,y,z]=word.form[i];
        int a=h[x], b=h[y], c=h[z];
        int ret=0;
        for (int j=0;j<used;++j) if (elements[j].count) {
            const int p=elements[j].p, q=elements[j].q;
            int dx=put(x,p);
            if (!dx) continue;
            --elements[j].count;
            int dy=put(y,p);
            if (dy) {
                int dz=put(z,q);
                if (dz) ret+=dx*dy*dz*(y==z ? 2:1)*product(i+1);
                h[z]=c;
                h[y]=b;
            }
            // The two orientations coincide in a single volume.
            if (y!=z) {
                dy=put(y,q);
                if (dy) {
                    int dz=put(z,p);
                    if (dz) ret-=dx*dy*dz*product(i+1);
                    h[z]=c;
                    h[y]=b;
                }
            }
            h[x]=a;
            ++elements[j].count;
        }
        return ret%prime;
    }
    // One substituted jet, and for k=2 one ordinary vector jet.
    int substitution(int p,int q,int v,int t,const int f[6]) {
        fill(h,h+6,0);
        copy(f,f+2*k,h+6);
        int sign=1;
        if (k==2) {
            h[10]=v;
            sign=put(word.x,q)*put(word.y,q);
            if (!sign) return 0;
        }
        int l=0;
        while (l<used && (elements[l].p!=p || elements[l].q!=t)) ++l;
        if (l<used) {
            ++elements[l].count;
            int s=elements[l].count*product(0);
            --elements[l].count;
            return sign*s;
        }
        elements[used++]={p,t,1};
        int s=product(0);
        --used;
        return sign*s;
    }
    int sum(int p,int q,int u,int v,const Point& pt) {
        int result=0;
        for (int t=0;t<5;++t) if (t!=u && t!=p) {
            int f[6]={u,t,pt.a,pt.b,pt.c,pt.d};
            // Adjacent transpositions visit all orders of the bivectors.
            for (int r=0;r<(k==2 ? 2:6);++r) {
                if (r) {
                    int m=r%2 ? 0:2;
                    swap(f[m],f[m+2]);
                    swap(f[m+1],f[m+3]);
                }
                // Gray code visits the orientations, returning to the first.
                for (int j=0;j<(1<<k);++j) {
                    result+=(j%2 ? -1:1)*substitution(p,q,v,t,f);
                    int m=2*min(k-1,__builtin_ctz(j+1));
                    swap(f[m],f[m+1]);
                }
            }
        }
        return result%prime;
    }
    int run(const Point& pt) {
        used=0;
        for (auto [p,q]:pt.rows) {
            int j=0;
            while (j<used && (elements[j].p!=p || elements[j].q!=q)) ++j;
            if (j<used) ++elements[j].count;
            else elements[used++]={p,q,1};
        }
        int w=sum(pt.p,pt.q,pt.u,pt.v,pt);
        if (k==2) w-=sum(pt.q,pt.p,pt.v,pt.u,pt);
        return (w%prime+prime)%prime;
    }
};

int main(int argc,char** argv) {
    bool sample=argc==2 && string(argv[1])=="--sample";
    assert(argc==1 || sample);
    int k,n;
    cin >> k >> n;
    assert((k==2 || k==3) && n>0 && n<=2338);
    vector<Point> tests(n);
    for (auto& pt:tests) pt.load(k);
    vector<Word> words(n);
    for (auto& word:words) word.load(k);
    string trailing;
    assert(!(cin >> trailing));
    if (sample) {
        assert(n>=6);
        for (int i=0;i<6;++i) {
            Eval evaluate{words[i],k,0,{},{}};
            for (int j=0;j<6;++j) cout << evaluate.run(tests[j]) << ' ';
        }
        cout << '\n';
        return 0;
    }
    // Row elimination. Previous normalized rows are stored by pivot index.
    // Each unsigned entry stays below 1009+2338*1008^2.
    vector<vector<unsigned>> pivot(n), matrix(n,vector<unsigned>(n));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int i=0;i<n;++i) {
        Eval evaluate{words[i],k,0,{},{}};
        for (int j=0;j<n;++j) matrix[i][j]=evaluate.run(tests[j]);
    }
    int determinant=1;
    for (int i=0;i<n;++i) {
        auto& row=matrix[i];
        if (i<6) for (int j=0;j<6;++j) cout << row[j] << ' ';
        int j=0;
        for (;j<n;++j) {
            row[j]%=prime;
            if (!row[j]) continue;
            if (pivot[j].empty()) break;
            unsigned f=prime-row[j];
            for (int l=j+1;l<n;++l) row[l]+=f*pivot[j][l];
        }
        assert(j<n);
        for (int l=j+1;l<n;++l) if (!pivot[l].empty()) determinant=-determinant;
        determinant=determinant*int(row[j])%prime;
        unsigned inv=1;
        while (inv*row[j]%prime!=1) ++inv;
        for (int l=j;l<n;++l) row[l]=(row[l]%prime)*inv%prime;
        pivot[j]=move(row);
    }
    cout << (determinant+prime)%prime << '\n';
}
