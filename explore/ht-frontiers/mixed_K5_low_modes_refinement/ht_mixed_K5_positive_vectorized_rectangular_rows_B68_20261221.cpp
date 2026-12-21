#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>
#include <stdexcept>
constexpr double eps=0x1p-50,tiny=0x1p-1022;
double D(double x){return x-std::abs(x)*eps-tiny;}
void checkStream(std::ifstream &in,std::vector<double>&x){
 if(!in.read((char*)x.data(),sizeof(double)*x.size()))
   throw std::runtime_error("invalid exact binary64 row data");
}
int main(int argc,char**argv){
 if(argc!=7)throw std::runtime_error("ni nj nk fx fy w");
 int I=std::atoi(argv[1]),J=std::atoi(argv[2]),K=std::atoi(argv[3]);
 for(int a:{I,J,K})if(a<1||a>4700)throw std::runtime_error("resource cap");
 std::ifstream xin(argv[4],std::ios::binary),ytin(argv[5],std::ios::binary),win(argv[6],std::ios::binary);
 std::vector<double> y(size_t(K)*J),a(J),x(K),w(J),yt(K);
 for(int j=0;j<J;j++){
   checkStream(ytin,yt);
   for(int k=0;k<K;k++)y[size_t(k)*J+j]=yt[k];
 }
 if(ytin.peek()!=EOF)throw std::runtime_error("trailing y bytes");
 for(double v:y)if(v!=0&&(!(v>=1e-90)||v>1e20))throw std::runtime_error("normal positive dot envelope");
 const double disc=D(1-(K+8)*eps);
 double sum=0;
 for(int i=0;i<I;i++){
   checkStream(xin,x);checkStream(win,w);
   for(double v:x)if(v!=0&&(!(v>=1e-90)||v>1e20))throw std::runtime_error("normal positive dot envelope");
   for(double v:w)if(v<0||!std::isfinite(v)||v>1e20)throw std::runtime_error("positive pair weight envelope");
   std::fill(a.begin(),a.end(),0);
   for(int k=0;k<K;k++){
      double z=x[k]; if(z==0)continue;
      const double* row=y.data()+size_t(k)*J;
      for(int j=0;j<J;j++)a[j]+=z*row[j];
   }
   for(int j=0;j<J;j++){
      if(!std::isfinite(a[j])||a[j]<0)throw std::runtime_error("invalid dot");
      double v=D(a[j]*disc);
      if(v>0&&w[j]>0)sum=D(sum+std::max(0.,D(v*w[j])));
   }
 }
 if(xin.peek()!=EOF||win.peek()!=EOF)throw std::runtime_error("trailing x/w bytes");
 if(!(std::isfinite(sum)&&sum>=0))throw std::runtime_error("invalid sum");
 std::printf("%.17g\n",sum);
}
