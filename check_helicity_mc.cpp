// O(3) helicity on periodic rectangles, with global rotational averaging.
#include <cmath>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
struct V{
    double x,y,z;
    V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
    V operator*(double a)const{return {x*a,y*a,z*a};}
};
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
double sample(int L,int M,double beta,int n,unsigned seed){
    mt19937_64 rng(seed);
    auto u=[&](){return ((rng()>>12)+.5)*0x1p-52;};
    int size=L*M;
    vector<V> s(size,{1.,0.,0.});
    vector<int> left(size),right(size);
    for(int i=0;i<size;i++){
        left[i]=i+(i%L==0?L-1:-1);
        right[i]=i+(i%L==L-1?1-L:1);
    }
    double total=0;
    for(int sw=-n/5;sw<n;sw++){
        for(int j=0;j<2;j++)for(int i=0;i<size;i++){
            V f=s[left[i]]+s[right[i]]+s[(i+L)%size]+s[(i+size-L)%size];
            double a=sqrt(dot(f,f));
            V p=a>0?f*(1/a):V{1,0,0};
            if(j){s[i]=p*(2*dot(s[i],p))+s[i]*(-1);continue;}
            a*=beta;
            double t=a>1e-9?1+log1p(u()*expm1(-2*a))/a:2*u()-1;
            V b=cross(p,abs(p.x)<.8?V{1,0,0}:V{0,1,0});
            b=b*(1/sqrt(dot(b,b)));
            double phi=2*acos(-1.)*u();
            s[i]=p*t+(b*cos(phi)+cross(p,b)*sin(phi))*sqrt(max(0.,1-t*t));
        }
        if(sw<0) continue;
        double e=0;
        V c{};
        for(int i=0;i<size;i++){
            e+=dot(s[i],s[right[i]]);
            c=c+cross(s[i],s[right[i]]);
        }
        total+=beta*(2*e-beta*dot(c,c))/(3*size);
    }
    return total/n;
}
int main(){
    int L,M,n;
    double beta;
    unsigned seed;
    while(cin>>L>>M>>beta>>n>>seed)
        cout<<sample(L,M,beta,n,seed)<<endl;
}
