// Continuous XY model, uniformly spread horizontal twist from 0 to pi.
// Local angular Metropolis, overrelaxation, and whole-box winding proposals.
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
int main() {
    double beta;
    int L, nodes, sweeps;
    unsigned long long seed;
    cin >> beta >> L >> nodes >> sweeps >> seed;
    mt19937_64 gen(seed);
    auto u = [&](){return ((gen()>>12)+.5)*0x1p-52;};
    double pi=acos(-1.), sum=0;
    int V=L*L;
    vector<int> left(V), right(V);
    for (int i=0;i<V;++i) {
        left[i]=i+(i%L==0 ? L-1 : -1);
        right[i]=i+(i%L==L-1 ? 1-L : 1);
    }
    for (int k=0;k<nodes;++k) {
        double t,w;
        cin >> t >> w;
        double a=t*pi/L;
        vector<double> theta(V);
        for (auto& x:theta) x=2*pi*u();
        for (int sw=-sweeps/5;sw<sweeps;++sw) {
            for (int i=0;i<V;++i) {
                double x=0,y=0;
                for (double b:{theta[left[i]]-a,theta[right[i]]+a,
                               theta[(i+L)%V],theta[(i+V-L)%V]}) {
                    x+=cos(b); y+=sin(b);
                }
                double phi=atan2(y,x), r=beta*hypot(x,y);
                double d=theta[i]-phi, p=d+(2*u()-1)*2.5/sqrt(beta);
                if (log(u())<r*(cos(p)-cos(d))) d=p;
                theta[i]=remainder(phi-d,2*pi);
            }
            double c=0,s=0;
            for(int i=0;i<V;++i) {
                double b=theta[right[i]]-theta[i]+a;
                c+=cos(b); s+=sin(b);
            }
            if(sw>=0) sum-=w*beta*pi*s/L;
            double shift=(u()<.5?1:-1)*2*pi/L;
            if(log(u())<beta*((cos(shift)-1)*c-sin(shift)*s))
                for(int i=0;i<V;++i) theta[i]+=shift*(i%L);
        }
    }
    cout.precision(15);
    cout << sum/sweeps << endl;
}
