// Integral evaluations of the original seven-input orbit columns.
// Input contains all nonzero sewing assignments, with no jet truncation.
#define ONLY_SYMBOLS
#include "../symbols.cpp"
using Big = __int128_t;

template<int X> void run(){
    Space<X, 7> space;
    vector<typename Space<X, 7>::Col> cols;
    int n, serial=0;
    cin>>n;
    rng.seed(6365);
    while(n--){
        int id;
        cin>>id;
        assert(id>=serial);
        while(serial<id){space.generate(serial);serial++;}
        cols.push_back(space.generate(serial++));
    }
    cin>>n;
    while(n--){
        Input data{};
        for(int j=0;j<7;j++){
            for(auto& a:data[j].p)cin>>a;
            for(auto& a:data[j].u)cin>>a;
        }
        assert(cin);
        auto& table=space.table;
        vector<int> values(2*table.atoms.size());
        table.evaluate(data,[&](int i,int y){
            values[i]=y;
            values[table.atoms.size()+i]=-y;
        });
        for(const auto& col:cols){
            Big total=0;
            for(const auto& word:col){
                Big v=1;
                for(auto atom:word){
                    v*=values[atom];
                    if(!v)break;
                }
                total+=v;
            }
            long long y=total;
            assert(y==total);
            cout<<y<<" ";
        }
        cout<<'\n';
    }
}
int main(){run<0>();run<2>();}
