// O(3) on H x W with a freely integrated SO(2) twist on the H-cycle.
// Exact angular block update and conditional Fourier observables (E55).
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using Z = complex<double>;
struct Vec {
    double x,y,z;
    Vec operator+(Vec b) const {return {x+b.x,y+b.y,z+b.z};}
    Vec operator*(double a) const {return {x*a,y*a,z*a};}
    Vec rot(Z a) const {return {x*a.real()-y*a.imag(),x*a.imag()+y*a.real(),z};}
    Z xy() const {return {x,y};}
};
double dot(Vec a,Vec b){return a.x*b.x+a.y*b.y+a.z*b.z;}
Vec cross(Vec a,Vec b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
struct Sample {
    mt19937_64 gen;
    double u(){return ((gen()>>12)+.5)*0x1p-52;}
    Vec draw(Vec f) {
        double a=sqrt(dot(f,f));
        Vec p=a>0?f*(1/a):Vec{1,0,0};
        double t=a>1e-9?1+log1p(u()*expm1(-2*a))/a:2*u()-1;
        Vec b=cross(p,abs(p.x)<.8?Vec{1,0,0}:Vec{0,1,0});
        b=b*(1/sqrt(dot(b,b)));
        double phi=2*acos(-1.)*u();
        return p*t+(b*cos(phi)+cross(p,b)*sin(phi))*sqrt(max(0.,1-t*t));
    }
    Z vm(double a) {
        // Best-Fisher rejection, using a uniform proposal at small a.
        if(a<.5){
            for(;;){
                Z z=polar(1.,2*acos(-1.)*u());
                if(log(u())<=a*(z.real()-1)) return z;
            }
        }
        double t=1+hypot(1.,2*a), b=(t-sqrt(2*t))/(2*a), r=(1+b*b)/(2*b);
        for(;;){
            double z=cos(acos(-1.)*u()), f=(1+r*z)/(r+z), c=a*(r-f), v=u();
            if(v<c*(2-c)||log(c/v)+1>=c)
                return {f,(u()>.5?1:-1)*sqrt(max(0.,1-f*f))};
        }
    }
    void run(int H,int W,double beta,int n,int M,int seam=1) {
        int size=H*W;
        vector<Vec> s(size);
        for(auto& v:s)v=draw({0,0,0});
        vector<double> hist(M+1),ratios(M+1),prod(M+1);
        vector<Z> corr(H);
        Z twist=1.;
        for(int it=-n/5;it<n;++it){
            for(int mode=0;mode<2;mode++)for(int i=0;i<size;++i){
                int x=i%H;
                Vec f=s[(i+H)%size]*(i>=size-H?seam:1)
                     +s[(i+size-H)%size]*(i<H?seam:1)
                     +(x?s[i-1]:s[i+H-1].rot(conj(twist)))
                     +(x<H-1?s[i+1]:s[i-H+1].rot(twist));
                double d=dot(f,f);
                s[i]=mode && d>1e-20?f*(2*dot(f,s[i])/d)+s[i]*(-1):draw(f*beta);
            }
            fill(corr.begin(),corr.end(),Z{});
            for(int i=0;i<size;i++)
                corr[i%H]+=conj(s[i].xy())*s[i%H==H-1?i-H+1:i+1].xy();
            Z phase=1.,shift=1.;
            fill(prod.begin(),prod.end(),1.);
            for(int x=0;x<H;x++){
                double d=abs(corr[x]), a=beta*d;
                Z c=d?corr[x]/d:Z(1.);
                phase*=c;
                for(int i=x;i<size;i+=H)s[i]=s[i].rot(shift);
                shift*=vm(a)*conj(c);
                if(it<0)continue;
                double r=0.;
                for(int m=M+32+int(a);m>=1;--m){
                    r=a/(2*m+a*r);
                    if(m<=M)ratios[m]=r;
                }
                double v=1.;
                for(int m=1;m<=M;m++){v*=ratios[m];prod[m]*=v;}
            }
            twist=shift;
            if(it<0)continue;
            Z mult=1.;
            for(int m=0;m<=M;m++){
                hist[m]+=prod[m]*mult.real();
                mult*=phase;
            }
        }
        for(int m=0;m<=M;m++) cout<<(m?" ":"")<<hist[m]/n;
        cout<<endl;
    }
};
#ifndef COLUMN_LIBRARY
int main(){
    int H,W,n,M;
    unsigned seed;
    double beta;
    cout.precision(14);
    while(cin>>H>>W>>beta>>n>>M>>seed){
        Sample s{mt19937_64(seed)};
        s.run(H,W,beta,n,M);
    }
}
#endif
