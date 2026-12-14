// Read only the generator of the column labels and its atom dictionary.
// Decode these words on arbitrary conserving inputs. No production
// determinant evaluator, insertion routine or Ward matrix is used.
#define ONLY_SYMBOLS
#include "../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/symbols.cpp"

using Scalar = long long;
using Row = array<Scalar,5>;
using Matrix = array<Row,5>;
struct Leg { Row momentum, polarization; };
using Data = array<Leg,7>;

Scalar product(const Row&a,const Row&b){
    Scalar x=0;
    for(int i=0;i<5;i++) x+=a[i]*b[i];
    return x;
}

Scalar determinant(Matrix a,int n=5){
    // Fraction-free elimination, with row pivoting.
    Scalar d=1, sg=1;
    for(int k=0;k<n-1;k++){
        int t=k;
        while(t<n && !a[t][k]) t++;
        if(t==n)return 0;
        if(t!=k){swap(a[t],a[k]);sg=-sg;}
        for(int i=k+1;i<n;i++)for(int j=k+1;j<n;j++){
            Scalar b=a[k][k]*a[i][j]-a[i][k]*a[k][j];
            assert(b%d==0);
            a[i][j]=b/d;
        }
        d=a[k][k];
    }
    return sg*a[n-1][n-1];
}

constexpr int mod=1000003;
template<int X> struct Evaluate{
    Space<X,7> generator;
    vector<pair<Scalar,typename Space<X,7>::Col>> table;
    void load(){
        int count;
        cin>>count;
        rng.seed(6365);
        int at=0;
        while(count--){
            int j;Scalar c;
            cin>>j>>c;
            while(at<j) generator.generate(at++);
            assert(at==j);
            auto labels=generator.generate(at++);
            if(c) table.emplace_back(c,move(labels));
        }
    }
    template<bool exact=false>
    Scalar eval(const Data&v)const{
        vector<Scalar> values;
        for(auto a:generator.table.atoms){
            Scalar z;
            if(a.i>=0){
                Row b=a.j<8?v[a.j].momentum:v[a.j-8].polarization;
                z=product(v[a.i].polarization,b);
            }else{
                Matrix m;
                int k=0;
                for(int j=0;j<7;j++)if(a.p&(1<<j))m[k++]=v[j].momentum;
                for(int j=0;j<7;j++)if(a.a&(1<<j))m[k++]=v[j].polarization;
                assert(k==5);
                z=determinant(m);
            }
            values.push_back(exact?z:z%mod);
        }
        int size=values.size();
        for(int i=0;i<size;i++)values.push_back(-values[i]);
        Scalar total=0;
        for(const auto& [c,words]:table){
            Scalar acc=0;
            for(const auto& w:words){
                Scalar z=1;
                for(int atom:w){
                    z*=values[atom];
                    if(!exact)z%=mod;
                    if(!z)break;
                }
                acc+=z;
            }
            if(!exact)acc%=mod;
            total+=c*acc;
        }
        return exact?total:total%mod;
    }
};

Evaluate<6> six;
Evaluate<4> four;
Evaluate<2> two;
Evaluate<0> zero;

Leg vertex(const vector<Leg>& v){
    assert(v.size()==4);
    Matrix m{},p{};
    Leg answer{};
    for(int i=0;i<4;i++){
        p[i]=v[i].momentum;
        for(int j=0;j<4;j++)m[i][j]=product(v[i].polarization,v[j].momentum);
        for(int j=0;j<5;j++)answer.momentum[j]+=p[i][j];
    }
    Scalar d=determinant(m,4);
    for(int i=0;i<5 && d;i++){
        p[4][i]=1;
        answer.polarization[i]=d*determinant(p);
        p[4][i]=0;
    }
    return answer;
}

Leg read_leg(){
    Leg l;
    for(auto&x:l.momentum)cin>>x;
    for(auto&x:l.polarization)cin>>x;
    assert(cin);
    return l;
}

void pairings(){
    array<Leg,9> v;
    Row total{};
    for(auto&l:v){
        l=read_leg();
        assert(!product(l.momentum,l.polarization));
        for(int j=0;j<5;j++)total[j]-=l.momentum[j];
    }
    Scalar first=0,second=0;
    // Bring the four chosen slots to the front. The six-slot
    // unshuffle is independent, and its outer four-current is
    // evaluated by changing just its first polarization.
    for(int s=0;s<512;s++){
        int n=__builtin_popcount(s);
        if(n!=4 && n!=6)continue;
        vector<Leg> chosen,left;
        int sign=1;
        for(int i=0;i<9;i++){
            if(s&(1<<i)){
                if(left.size()%2)sign=-sign;
                chosen.push_back(v[i]);
            }else left.push_back(v[i]);
        }
        Data args{};
        args[6].momentum=total;
        if(n==4){
            args[0]=vertex(chosen);
            if(args[0].polarization==Row{})continue;
            copy(left.begin(),left.end(),args.begin()+1);
            args[6].polarization[0]=1;
            first+=sign*six.eval<true>(args);
        }else{
            copy(chosen.begin(),chosen.end(),args.begin());
            Leg inserted{};
            for(auto&l:chosen)for(int j=0;j<5;j++)inserted.momentum[j]+=l.momentum[j];
            left.insert(left.begin(),inserted);
            for(int j=0;j<5;j++)args[6].momentum[j]=-inserted.momentum[j];
            for(int k=0;k<5;k++){
                left[0].polarization[k]=1;
                args[6].polarization[k]=vertex(left).polarization[0];
                left[0].polarization[k]=0;
            }
            if(args[6].polarization!=Row{})second+=sign*six.eval<true>(args);
        }
    }
    cout<<first<<' '<<second<<'\n';
}

int main(){
    six.load();four.load();two.load();zero.load();
    int n;
    cin>>n;
    while(n--)pairings();
    int x;
    while(cin>>x){
        Data v{};
        for(auto&l:v)l=read_leg();
        Scalar answer=x==6?six.eval(v):x==4?four.eval(v):x==2?two.eval(v):zero.eval(v);
        cout<<answer<<'\n';
    }
}
