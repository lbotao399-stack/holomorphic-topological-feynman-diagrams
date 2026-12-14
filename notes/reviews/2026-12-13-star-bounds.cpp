// Independent packing: first form labelled rows, then evaluate their signs directly.
#include "order-masks.hpp"
struct Cond{int sign;vector<int> ids;};
using Tests=vector<vector<Cond>>;
struct Candidate{Mask edges;Tests checks;};
vector<long long> run(int r){
    int cnt=r==3?60:6;
    for(int i=0,v;i<cnt*6;i++)cin>>v;
    map<Mask,vector<pair<Candidate,array<int,13>>>> data;
    long long retained=0;
    for(int m;cin>>m && m;){
        array<Triple,13> cells;
        for(auto &cell:cells)for(int &x:cell)cin>>x;
        vector<array<int,6>> pattern(m);
        vector<vector<vector<pair<int,vector<Triple>>>>> rules(m);
        for(int i=0;i<m;i++){
            for(int &x:pattern[i])cin>>x;
            int k;cin>>k;
            rules[i].resize(k);
            for(auto &group:rules[i]){
                int u;cin>>u;group.resize(u);
                for(auto &[sg,list]:group){
                    int size;cin>>sg>>size;
                    list.resize(size);
                    for(auto &cell:list)for(int &x:cell)cin>>x;
                }
            }
        }
        assert(cin);
        P p={0,7,8,1,2,3,4,5,6};
        do{
            auto edge=[&](int i,int j){
                int a=min(p[i],p[j]),b=max(p[i],p[j]);
                return bit(b*(b-1)/2+a);
            };
            auto ix=[&](Triple t){return code(p[t[0]],p[t[1]],p[t[2]]);};
            bool ok=true;
            for(auto [a,b,c]:cells)if((a==2&&p[b]>p[c])||(b==2&&p[c]>p[a])||(c==2&&p[a]>p[b]))ok=false;
            if(!ok)continue;
            Mask disk=0;
            array<int,13> faces;
            int n=0;
            for(auto [a,b,c]:cells){
                faces[n++]=ix({a,b,c});
                disk|=edge(a,b)|edge(a,c)|edge(b,c);
            }
            Bits f=face[faces[0]];
            for(int j=1;j<13;j++)f&=face[faces[j]];
            if(f.none())continue;
            retained+=m;
            for(int j=0;j<m;j++){
                auto pat=pattern[j];
                Mask key=0;
                for(int i=1;i<=r;i++)key|=edge(3+pat[0],3+pat[i]);
                if(r==3)key|=edge(3+pat[4],3+pat[5]);
                Candidate c={disk,Tests()};
                for(auto &block:rules[j]){
                    vector<Cond> tests;
                    for(auto &[sg,list]:block){
                        Cond row={sg,{}};
                        for(auto &v:list)row.ids.push_back(ix(v));
                        tests.push_back(move(row));
                    }
                    c.checks.push_back(move(tests));
                }
                data[key].emplace_back(move(c),faces);
            }
        }while(next_permutation(p.begin()+3,p.end()));
    }
    assert(data.size()==cnt);
    vector<long long> sum(N);
    long long total=0,mx=0;
    for(auto &[key,list]:data){
        vector<vector<Mask>> allowed(N);
        for(auto &[c,tri]:list){
            Bits f=face[tri[0]];
            for(int i=1;i<13;i++)f&=face[tri[i]];
            for(auto k=f._Find_first();k<N;k=f._Find_next(k)){
                bool good=true;
                for(auto &block:c.checks){
                    bool pass=false;
                    for(auto &test:block){
                        int sign=test.sign;
                        for(int x:test.ids)if(!face[x].test(k))sign=-sign;
                        if(sign>0){pass=true;break;}
                    }
                    if(!pass){good=false;break;}
                }
                if(good)allowed[k].push_back(c.edges);
            }
        }
        for(int i=0;i<N;i++){
            auto &v=allowed[i];
            sort(v.begin(),v.end());
            v.erase(unique(v.begin(),v.end()),v.end());
            long long score=pivots(v);
            total+=score;
            mx=max(mx,score);
            sum[i]+=score*score;
        }
    }
    cout<<r<<" "<<retained<<" "<<total<<" "<<mx<<" "<<*max_element(sum.begin(),sum.end())<<"\n";
    return sum;
}

int main(){
    auto price=derive_masks();
    auto small=run(3);
    auto large=run(5);
    long long gap=LLONG_MIN;
    for(int i=0;i<N;i++)gap=max(gap,200*small[i]-price[i]);
    cout<<price.size()<<" "<<gap<<"\n";
}
