// Continuous S^2 thermodynamic integration. Diagnostic only.
// g=diag(1,-1,-1) on the x seam, h=diag(-1,1,-1) on the y seam.
// Input: beta mode nodes sweeps seed, followed by Gauss nodes/weights on [0,1].
// Modes 0,1,2 estimate log r(2,2), log r(2,4), log r(4,4).
// Mode 3 estimates log P by rewiring two 2x4 tori to one 4x4.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using namespace std;

struct V {
    double x,y,z;
    V operator+(V b) const {return {x+b.x,y+b.y,z+b.z};}
    V operator*(double c) const {return {x*c,y*c,z*c};}
    V times(V b) const {return {x*b.x,y*b.y,z*b.z};}
};
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct Edge {int i,j; V base,slope;};
using State = array<V,16>;

struct Sampler {
    mt19937_64 rng;
    explicit Sampler(unsigned long long seed):rng(seed){}
    double u(){return ((rng()>>12)+.5)*0x1p-52;}
    V draw(V f){
        double a=sqrt(dot(f,f));
        V n=a>0?f*(1/a):V{1,0,0};
        double t=a>1e-8?1+log1p(-u()*(-expm1(-2*a)))/a:2*u()-1;
        V b=cross(n,abs(n.x)<.8?V{1,0,0}:V{0,1,0});
        b=b*(1/sqrt(dot(b,b)));
        double phi=6.283185307179586*u();
        return n*t+(b*cos(phi)+cross(n,b)*sin(phi))*sqrt(max(0.,1-t*t));
    }
    double run(double beta,int mode,int N,int sweeps,const vector<double>& t,
               const vector<double>& w){
        int m=mode<2?2:4, n=mode==0?2:4;
        V I{1,1,1},h{-1,1,-1},zero{};
        vector<Edge> edges;
        for(int y=0;y<n;++y)for(int x=0;x<m;++x){
            int i=y*m+x;
            edges.push_back({i,(i+m)%(n*m),y==n-1?h:I,zero});
            if(mode==3 && x%2==1){
                edges.push_back({i,i-1,I,I*(-1)});
                edges.push_back({i,y*m+(x+1)%m,zero,I});
            }else{
                V slope=(mode!=3 && x==m-1)?V{0,-2,-2}:zero;
                edges.push_back({i,y*m+(x+1)%m,I,slope});
            }
        }
        vector<vector<pair<int,V>>> adj(N*m*n);
        for(int j=0;j<N;j++) for(auto e:edges){
            V c=(e.base+e.slope*t[j])*beta;
            adj[j*m*n+e.i].push_back({e.j,c});
            adj[j*m*n+e.j].push_back({e.i,c});
        }
        vector<State> a(N);
        for(auto& s:a)for(auto& v:s)v=draw(zero);
        vector<double> deriv(N);
        double sum=0;
        for(int sweep=-sweeps/5;sweep<sweeps;++sweep){
            for(int j=0;j<N;++j){
                auto& s=a[j];
                for(int over=0;over<=1;++over)for(int i=0;i<n*m;i++){
                    V f{};
                    for(auto [k,c]:adj[j*m*n+i])f=f+s[k].times(c);
                    if(over && dot(f,f)>1e-15) s[i]=f*(2*dot(f,s[i])/dot(f,f))+s[i]*(-1);
                    else s[i]=draw(f);
                }
                deriv[j]=0;
                for(auto e:edges)deriv[j]+=beta*dot(s[e.i],s[e.j].times(e.slope));
                if(sweep>=0)sum+=deriv[j]*w[j];
            }
            for(int j=(sweep%2!=0);j<N-1;j+=2){
                double logratio=(t[j+1]-t[j])*(deriv[j]-deriv[j+1]);
                if(log(u())<logratio) swap(a[j],a[j+1]);
            }
        }
        return sum/sweeps;
    }
};
int main(){
    double beta; int mode,N,sweeps; unsigned long long seed;
    cout.precision(15);
    while(cin>>beta>>mode>>N>>sweeps>>seed){
        vector<double> t(N),w(N);
        for(int i=0;i<N;i++)cin>>t[i]>>w[i];
        cout<<Sampler(seed).run(beta,mode,N,sweeps,t,w)<<endl;
    }
}
