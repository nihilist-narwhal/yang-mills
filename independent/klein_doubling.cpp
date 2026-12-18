// Generalisation of Codex's check_klein.cpp mode 0/2 to any L x L torus.
// Estimates log r_L = log Z_{g,h}(L,L) - log Z_{I,h}(L,L) by thermodynamic
// integration of the x-seam coupling from I to g=diag(1,-1,-1), with replica
// exchange between Gauss-Legendre nodes. Heat bath + overrelaxation sweeps.
// Input: beta L nodes sweeps seed, then nodes lines "t w" on [0,1].
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
struct V{double x,y,z;
 V operator+(V b)const{return{x+b.x,y+b.y,z+b.z};}
 V operator*(double c)const{return{x*c,y*c,z*c};}
 V times(V b)const{return{x*b.x,y*b.y,z*b.z};}};
static inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static inline V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct Edge{int i,j;V base,slope;};
int main(){
 double beta;int L,N,sweeps;unsigned long long seed;cout.precision(15);
 while(cin>>beta>>L>>N>>sweeps>>seed){
  vector<double>t(N),w(N);for(int i=0;i<N;i++)cin>>t[i]>>w[i];
  mt19937_64 rng(seed);
  auto u=[&](){return((rng()>>12)+.5)*0x1p-52;};
  auto draw=[&](V f){double a=sqrt(dot(f,f));V n=a>0?f*(1/a):V{1,0,0};
   double tt=a>1e-8?1+log1p(-u()*(-expm1(-2*a)))/a:2*u()-1;
   V b=cross(n,fabs(n.x)<.8?V{1,0,0}:V{0,1,0});b=b*(1/sqrt(dot(b,b)));
   double phi=6.283185307179586*u();
   return n*tt+(b*cos(phi)+cross(n,b)*sin(phi))*sqrt(max(0.,1-tt*tt));};
  V I{1,1,1},h{-1,1,-1},zero{0,0,0};int S=L*L;vector<Edge>edges;
  for(int y=0;y<L;++y)for(int x=0;x<L;++x){int i=y*L+x;
   edges.push_back({i,((y+1)%L)*L+x,y==L-1?h:I,zero});
   edges.push_back({i,y*L+(x+1)%L,I,x==L-1?V{0,-2,-2}:zero});}
  vector<vector<pair<int,V>>>adj((size_t)N*S);
  for(int j=0;j<N;j++)for(auto e:edges){V c=(e.base+e.slope*t[j])*beta;
   adj[(size_t)j*S+e.i].push_back({e.j,c});adj[(size_t)j*S+e.j].push_back({e.i,c});}
  vector<vector<V>>a(N,vector<V>(S));for(auto&s:a)for(auto&v:s)v=draw(zero);
  vector<double>deriv(N);double sum=0;
  for(int sw=-sweeps/5;sw<sweeps;++sw){
   for(int j=0;j<N;++j){auto&s=a[j];
    for(int over=0;over<=1;++over)for(int i=0;i<S;i++){V f{0,0,0};
     for(auto&[k,c]:adj[(size_t)j*S+i])f=f+s[k].times(c);
     if(over&&dot(f,f)>1e-15)s[i]=f*(2*dot(f,s[i])/dot(f,f))+s[i]*(-1);else s[i]=draw(f);}
    deriv[j]=0;for(auto&e:edges)if(e.slope.y!=0)deriv[j]+=beta*dot(s[e.i],s[e.j].times(e.slope));
    if(sw>=0)sum+=deriv[j]*w[j];}
   for(int j=(sw%2!=0);j<N-1;j+=2){double lr=(t[j+1]-t[j])*(deriv[j]-deriv[j+1]);
    if(log(u())<lr)swap(a[j],a[j+1]);}}
  cout<<sum/sweeps<<endl;}
}
