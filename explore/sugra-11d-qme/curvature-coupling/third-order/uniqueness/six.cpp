// Pair each signed orbit of tensor monomials with the fused seven-wave rows.
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Row = array<int,37>;
using Index = array<int,7>;
const int P = 1009;

int main() {
    int n,m;
    cin>>n>>m;
    vector<vector<Row>> tests(n);
    for(auto& r:tests) {
        int size;
        cin>>size;
        assert(size<=21);
        r.resize(size);
        for(auto& a:r) for(int& x:a) {
            cin>>x;
            assert(0<=x && x<P);
        }
    }
    vector<vector<int>> piv(n);
    int rank=0;
    for(int i=0;i<m;i++) {
        int size;
        cin>>size;
        assert(size<=120);
        vector<Index> c(size);
        for(auto& a:c) {
            for(int& x:a) cin>>x;
            assert(-120<=a[0] && a[0]<=120);
            for(int j=1;j<=6;j++) assert(0<=a[j] && a[j]<6);
        }
        vector<int> col(n);
        for(int r=0;r<n;r++) {
            long long z=0;
            for(auto& y:tests[r]) {
                long long t=0;
                for(auto& a:c) {
                    int x=y[1+a[1]]*y[7+a[2]]*y[13+a[3]]%P;
                    int v=y[19+a[4]]*y[25+a[5]]*y[31+a[6]]%P;
                    t+=x*v*a[0];
                }
                z+=t*y[0];
            }
            col[r]=(P+z%P)%P;
        }
        for(int j=0;j<n;j++) if(col[j]) {
            auto& u=piv[j];
            if(u.empty()) {
                u=col;
                rank++;
                break;
            }
            for(int k=n-1;k>=j;k--) col[k]=(u[j]*col[k]-col[j]*u[k])%P;
        }
    }
    assert(cin);
    cout<<rank<<endl;
}
