#define SIMPLEX_LIBRARY
#include "../simplex.cpp"

#include <unordered_map>

using U=uint64_t;
struct Face{int w;array<int,4> r;};
using S=std::array<int,5>;
unordered_map<U,int> f;
void expand(const string& g,const vector<Face>& faces){
    vector<int> cycles;
    for(auto z:faces)for(int r:z.r)cycles.push_back(r);
    sort(cycles.begin(),cycles.end());cycles.erase(unique(cycles.begin(),cycles.end()),cycles.end());
    S p={0,1,2,3,4};
    int parity=1;
    int tail[10],head[10],a[10],b[10],s[10];
    int m=0;
    for(int j=0;j<10;j++){
        tail[j]=j/2;
        head[j]=g[j]-'2';
        s[j]=head[j]>=0 ? 1<<m++:0;
    }
    int runs=1<<m;
    do{
        parity=1;
        for(int j=0;j<5;j++)for(int k=0;k<j;k++)if(p[k]>p[j])parity=-parity;
        int minus=0;
        for(int j=0;j<10;j++){
            a[j]=0x11111 & (-1u<<(4*p[tail[j]]));
            b[j]=head[j]<0?0:0x11111 & (-1u<<(4*p[head[j]]));
            if(a[j]<b[j]){swap(a[j],b[j]);minus+=s[j];}
        }
        for(int u=0;u<runs;u++){
            int chi=__builtin_parity(unsigned(minus&u))?-parity:parity;
            int E[10],R[1024];
            for(int j=0;j<10;j++)E[j]=a[j]+((u&s[j])?-b[j]:b[j]);
            for(int r:cycles){
                int h=0;
                for(int k=r;k;k&=k-1)h+=E[__builtin_ctz(k)];
                assert(!(h&0x11111));
                R[r]=(h&14)/2+(h&224)/4+(h&3584)/8+(h&57344)/16+(h&917504)/32;
            }
            for(const auto& z:faces){
                int a=R[z.r[0]],b=R[z.r[1]],c=R[z.r[2]],d=R[z.r[3]],w=z.w*chi;
                auto sw=[&](int& x,int& y){if(x>y){swap(x,y);w=-w;}};
                sw(a,b);sw(c,d);sw(a,c);sw(b,d);sw(b,c);
                if(a==b || b==c || c==d)continue;
                U key=(((U(a)<<15 | b)<<15 | c)<<15 | d);
                f[key]+=w;
            }
        }
    }while(next_permutation(p.begin(),p.end()));
}

unordered_map<U,Index> raw;
size_t total=0;
void run_graph(string g,int n){
    map<array<int,4>,int> cnt;
    for(int i=0;i<n;i++){
        int w,a[5];
        cin>>w;
        for(auto& c:a)cin>>c;
        for(int j=0;j<5;j++){
            std::array<int,4> b{};
            for(int k=0;k<5;k++)if(k!=j)b[k-(k>j)]=a[k];
            cnt[b]+=(j%2 ? -1:1)*w;
        }
    }
    vector<Face> faces;
    for(auto [c,w]:cnt)if(w)faces.push_back({w,c});
    f.clear();
    expand(g,faces);
    vector<Index> terms;
    for(auto [key,w]:f)if(w){
        auto it=raw.find(key);
        if(it!=raw.end()){
            if(it->second.second)terms.emplace_back(it->second.first,w*it->second.second);
            continue;
        }
        Matrix B{};U k=key;
        for(int i=4;i>=0;i--){
            for(int j=0;j<5;j++){
                B[i][j]=i==0 ? 1 : k&7;
                B[i][5]+=B[i][j];
                k>>=3;
            }
        }
        auto [idx,sg]=insert_node(B,5);
        raw[key]={idx,sg};
        if(sg)terms.emplace_back(idx,sg*w);
    }
    sort(terms.begin(),terms.end());
    size_t used=0;
    for(size_t i=0;i<terms.size();){
        int j=terms[i].first,w=0;
        while(i<terms.size() && terms[i].first==j)w+=terms[i++].second;
        if(w)terms[used++]={j,w};
    }
    terms.resize(used);
    terms.shrink_to_fit();
    total+=used;
    graphs.push_back({5,5,g,move(terms)});
    if(graphs.size()%100==0){
        cerr<<graphs.size()<<" "<<total<<" "<<raw.size();
        for(int m=2;m<=5;m++)cerr<<" "<<nodes[m].size();
        cerr<<endl;
    }
}

void build(){
    string g;int n;
    while(cin>>g>>n)run_graph(g,n);
    unordered_map<U,Index>().swap(raw);
    unordered_map<U,int>().swap(f);
    for(int m=1;m<=5;m++) {
        int slope=0,ma=0,mb=0;
        for(auto& node:nodes[m]) {
            int a=abs(node.a),b=node.b;
            ma=max(ma,a); mb=max(mb,b);
            if(a)slope=max(slope,(b+a-1)/a);
        }
        cerr<<"size "<<m<<" count "<<nodes[m].size()<<" a "<<ma<<" b "<<mb<<" b/a <= "<<slope<<"\n";
        seen[m].clear();
    }
}

// Store the integrated scalar contribution of each size-four node.
// By linearity its parent incidences can be applied after every step.
vector<Z> integral;
void ordinary(int half){
    vector<Power> previous;
    for(int m=1;m<=4;m++){
        vector<Power> current(m<4 ? nodes[m].size():0);
        size_t id=0;
        for(Node& node:nodes[m]){
            Power J{};
            J[0]=half ? node.value : m==1 ? ONE:0;
            for(auto [i,w]:node.lower){
                const Power& V=previous[i];
                int t=half?0:1;
                if(w==1)for(int k=1;k<=N;k++)J[k]-=V[k-1+t];
                else if(w==-1)for(int k=1;k<=N;k++)J[k]+=V[k-1+t];
                else for(int k=1;k<=N;k++)J[k]-=V[k-1+t]*w;
            }
            for(int k=1;k<=N;k++)J[k]/=half ? 2*k:k;
            node.value=accumulate(J.begin(),J.end(),Z(0));
            int a=node.a,b=node.b;
            int p=half==1 ? 2:1, q=half<2 ? 1 : 1<<(half-2);
            int A=half ? 2*(a*q+b*p) : 2*b;
            int B=half ? -b*p:a;
            int C=half ? 2*b*p:2*b;
            Power local;
            Power& V=m==4 ? local:current[id];
            if(abs(A)>=abs(B)){
                Z prev=0;
                for(int k=0;k<=N;k++)prev=V[k]=(C*J[k]-B*prev)/A;
            } else {
                V[N]=0;
                for(int k=N;k>0;k--)V[k-1]=(C*J[k]-A*V[k])/B;
            }
            if(m==4)for(int k=1;k<=N;k++)
                integral[id]-=half ? V[k-1]/(2*k):V[k]/k;
            id++;
        }
        previous=move(current);
    }
}

template<int m> void terminal(vector<Series<m-1>> previous) {
    vector<Series<m>> current(m<4 ? nodes[m].size():0);
    size_t id=0;
    for(Node& node:nodes[m]){
        Series<m> J{};
        for(auto [i,w]:node.lower){
            const Series<m-1>& V=previous[i];
            for(int k=0;k<=LOGS;k++)for(int d=0;d<m-1;d++)J[k][d]+=V[k][d]*w;
        }
        for(int d=m-1;d>0;d--)J[0][d]=J[0][d-1]/d;
        J[0][0]=node.value;
        for(int k=1;k<=LOGS;k++){
            for(int d=m-2;d>=0;d--)J[k][d]=(J[k][d]-(d+1)*J[k][d+1])/k;
            J[0][0]-=J[k][0];
        }
        node.value=J[0][0];
        Series<m> local{};
        Series<m>& V=m==4 ? local:current[id];
        if(!node.a)V=J;
        else {
            int a=node.a*(1<<(HALVES-1)),b=node.b;
            for(int k=1;k<=LOGS;k++)for(int d=0;d<m;d++)
                V[k][d]=b*(J[k-1][d]-V[k-1][d])/a;
        }
        if constexpr(m==4){
            for(int k=1;k<=LOGS;k++){
                Z y=0;
                for(int d=3;d>=0;d--)y=(V[k][d]-(d+1)*y)/k;
                integral[id]-=y;
            }
        }
        id++;
    }
    vector<Series<m-1>>().swap(previous);
    if constexpr(m<4)terminal<m+1>(move(current));
}

int main(){
    build();
    for(int m=1;m<=4;m++)for(const auto& node:nodes[m])
        assert(!node.a || node.b<=32*abs(node.a));
    integral.resize(nodes[4].size());
    for(int h=0;h<=HALVES;h++){
        ordinary(h);
        cerr<<"completed step "<<h<<"\n";
    }
    terminal<1>({});
    for(Node& node:nodes[5]){
        for(auto [i,w]:node.lower)node.value+=w*integral[i];
    }
    for(const auto& graph:graphs){
        long long L=0;
        Z result=0;
        for(auto [i,w]:graph.terms){
            result+=nodes[5][i].value*w;
            L+=abs(w);
        }
        cout<<graph.n<<" "<<graph.graph<<" "<<L<<" "<<decimal(result)<<"\n";
    }
}
