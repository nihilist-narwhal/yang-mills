// Independent XY twist sampler (Claude, 2026-12-19).
// log r_L = log Z(pi) - log Z(0) on an L x L torus, weight exp(beta * sum cos(theta_j - theta_i - A_ij)),
// with A = alpha on horizontal seam bonds (x = L-1 -> 0), 0 elsewhere.
// Thermodynamic integration in alpha with replica exchange between Gauss-Legendre nodes.
// Local moves: Metropolis + overrelaxation. Optional global move: theta(x,y) += 2*pi*k*x/L, k = +-1,
// which changes the horizontal winding (every horizontal bond shifts by 2*pi*k/L). k is drawn uniformly from {+1,-1}:
// an earlier version tried k=-1 then k=+1 deterministically, which is not a symmetric proposal and biased log r by ~+0.3.
// Input lines: beta L nodes sweeps seed winding(0/1), then nodes lines "t w" on [0,1].
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
int main(){
  double beta; int L,N,sweeps,wind; unsigned long long seed; cout.precision(12);
  while(cin>>beta>>L>>N>>sweeps>>seed>>wind){
    vector<double> t(N),w(N); for(int i=0;i<N;i++) cin>>t[i]>>w[i];
    mt19937_64 rng(seed); uniform_real_distribution<double> U(0,1);
    const double PI=M_PI; int S=L*L;
    auto idx=[&](int x,int y){return ((y+L)%L)*L+(x+L)%L;};
    vector<vector<double>> th(N,vector<double>(S));
    for(auto&v:th) for(auto&a:v) a=2*PI*U(rng);
    auto energy=[&](const vector<double>&s,double al){ double E=0;
      for(int y=0;y<L;y++) for(int x=0;x<L;x++){ int i=idx(x,y);
        E+=cos(s[idx(x+1,y)]-s[i]-(x==L-1?al:0)); E+=cos(s[idx(x,y+1)]-s[i]); } return E; };
    auto deriv=[&](const vector<double>&s,double al){ double D=0;   // d/d alpha of beta*sum cos
      for(int y=0;y<L;y++){ int i=idx(L-1,y); D+=beta*sin(s[idx(0,y)]-s[i]-al);} return D; };
    vector<double> dv(N); double acc=0;
    for(int sw=-sweeps/5; sw<sweeps; ++sw){
      for(int j=0;j<N;j++){ double al=PI*t[j]; auto&s=th[j];
        for(int pass=0;pass<3;pass++) for(int i=0;i<S;i++){ int x=i%L,y=i/L;
          // local field: sum over neighbours of e^{i(theta_n - A)} as seen from site i
          double fx=0,fy=0; auto add=[&](double ang){fx+=cos(ang);fy+=sin(ang);};
          add(s[idx(x+1,y)]-(x==L-1?al:0)); add(s[idx(x-1,y)]+(x==0?al:0)); add(s[idx(x,y+1)]); add(s[idx(x,y-1)]);
          double phi=atan2(fy,fx), R=hypot(fx,fy);
          if(pass<2){ double prop=s[i]+(U(rng)-.5)*2.5, dE=beta*R*(cos(prop-phi)-cos(s[i]-phi));
            if(dE>=0||U(rng)<exp(dE)) s[i]=prop; }
          else s[i]=2*phi-s[i];                       // overrelaxation (energy preserving)
        }
        if(wind){ { int k=(U(rng)<.5)?1:-1; vector<double> s2=s;   // random direction: symmetric proposal
            for(int y=0;y<L;y++) for(int x=0;x<L;x++) s2[idx(x,y)]+=2*PI*k*x/L;
            double dE=beta*(energy(s2,al)-energy(s,al)); if(dE>=0||U(rng)<exp(dE)) s=s2; } }
        dv[j]=deriv(s,al); if(sw>=0) acc+=w[j]*dv[j];
      }
      for(int j=(sw&1);j<N-1;j+=2){ // swap neighbouring alpha nodes
        double a1=PI*t[j],a2=PI*t[j+1];
        double lr=beta*(energy(th[j],a2)+energy(th[j+1],a1)-energy(th[j],a1)-energy(th[j+1],a2));
        if(lr>=0||U(rng)<exp(lr)) swap(th[j],th[j+1]); }
    }
    cout<<PI*acc/sweeps<<endl;   // integral over alpha in [0,pi] = pi * sum w_j f(pi t_j)
  }
}
