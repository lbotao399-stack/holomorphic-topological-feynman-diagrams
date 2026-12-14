// The earlier review supplies the six-triangle determinant and the lower-set transform.
#include "cycle-audit.hpp"

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    initialize();
    vector<int> codes;
    vector<Powers> exponents;
    for (int c=0;c<1679616;c++) {
        Powers z{};
        int t=c;
        for (int i=2;i<=9;i++,t/=6) z[i]=t%6;
        if (!support(z)) continue;
        assert(codes.size()<total);
        codes.push_back(c);
        index_at[c]=codes.size();
        exponents.push_back(z);
    }
    unordered_map<u,Triple> periods;
    periods.reserve(136940);
    for(int i=0;i<136940;i++) {
        Powers a; for(int &v:a) cin>>v;
        Triple row; for(u &v:row) cin>>v;
        assert(cin && periods.emplace(key(a),row).second);
    }
    vector<Powers> restored=exponents;
    size_t count=0;
    for (auto &z:restored) {
        z[1]=15;
        for(int j=2;j<=9;j++) z[1]-=z[j];
        if (!support(z)) z[1]=-1;
        else count++;
    }
    cout<<codes.size()<<' '<<count<<'\n'<<flush;
    int sign;
    while (cin>>sign) {
        for (int &v:L) cin >> v;
        for (auto &s:src) {
            s=Source{};
            s.read(sign);
        }
        assert(cin);
        for (size_t i=0;i<codes.size();i++)
            columns[i]=evaluate(exponents[i]);
        interpolate(codes);
        vector<u> output[3];
        l sums[3][3]={};
        for (size_t i=0;i<codes.size();i++) {
            auto &z=restored[i];
            if (z[1]<0) {
                assert(columns[i]==Triple{});
                continue;
            }
            Powers a{};
            for (int j=0;j<10;j++) {
                a[j]=5+L[j]-z[j];
                assert(a[j]>0 && a[j]<9);
            }
            Triple entry=periods.at(key(a));
            for(int j=0;j<3;j++) {
                output[j].push_back(columns[i][j]);
                for(int k=0;k<3;k++) sums[j][k]+=mul(columns[i][j],entry[k]);
            }
        }
        for (auto &line:sums)
            cout<<line[0]%p<<' '<<line[1]%p<<' '<<line[2]%p<<'\n';
        for (auto &line:output)
            for (u val:line)
                for (int i=0;i<4;i++) cout.put((val>>(8*i))&255);
        cout.flush();
    }
}
