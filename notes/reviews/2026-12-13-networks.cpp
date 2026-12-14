// Reuse the cycle solver and interpolation from the full-level audit.
#include "cycle-audit.hpp"

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    initialize();
    int sign; cin >> sign;
    for (int &v:L) cin >> v;
    for (auto &s:src) s.read(sign);
    vector<int> codes;
    for (int c=0;c<1679616;c++) {
        Powers z{};
        int t=c;
        for (int i=2;i<=9;i++,t/=6) z[i]=t%6;
        if (!support(z)) continue;
        assert(codes.size()<total);
        columns[codes.size()]=evaluate(z);
        codes.push_back(c);
        index_at[c]=codes.size();
    }
    interpolate(codes);
    unordered_map<u,Triple> periods;
    periods.reserve(136940);
    for(int i=0;i<136940;i++) {
        Powers a; for(int &v:a) cin>>v;
        Triple row; for(u &v:row) cin>>v;
        assert(cin && periods.emplace(key(a),row).second);
    }
    vector<u> output[3];
    l sums[3][3]={};
    for (size_t i=0;i<codes.size();i++) {
        int c=codes[i];
        Powers z{};
        z[1]=15;
        for(int j=2;j<=9;j++,c/=6) z[1]-=(z[j]=c%6);
        if (!support(z)) {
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
    cout<<codes.size()<<' '<<output[0].size()<<'\n';
    for (auto &line:sums)
        cout<<line[0]%p<<' '<<line[1]%p<<' '<<line[2]%p<<'\n';
    for (auto &line:output)
        for (u val:line)
            for (int i=0;i<4;i++) cout.put((val>>(8*i))&255);
}
