// Independent sign-cluster estimate of Z(-I)/Z(I) in the y direction.
// The other modes reuse E55 at vertical seam +1 or -1.
#define COLUMN_LIBRARY
#include "check_columns.cpp"
struct Set {
    vector<int> p;
    vector<int> bit;
    explicit Set(int n):p(n,-1),bit(n,0){}
    int root(int i) {
        if(p[i]<0)return i;
        int j=p[i];
        p[i]=root(j);
        bit[i]^=bit[j];
        return p[i];
    }
    bool join(int i,int j,int cut) {
        int a=root(i),b=root(j);
        int parity=bit[i]^bit[j]^cut;
        if(a==b)return parity==0;
        if(p[a]>p[b])swap(a,b);
        p[a]+=p[b];p[b]=a;bit[b]=parity;
        return true;
    }
};
struct FK:Sample {
    double estimate(int L,double beta,int n) {
        int size=L*L;
        vector<Vec> s(size);
        for(auto& v:s)v=draw({0,0,0});
        int ok=0;
        for(int it=-n/5;it<n;it++){
            for(int mode=0;mode<2;mode++)for(int i=0;i<size;i++){
                int x=i%L;
                Vec f=s[(i+L)%size]+s[(i+size-L)%size]
                     +(x?s[i-1]:s[i+L-1])+(x<L-1?s[i+1]:s[i-L+1]);
                double d=dot(f,f);
                s[i]=mode && d>1e-20?f*(2*dot(f,s[i])/d)+s[i]*(-1):draw(f*beta);
            }
            if(it<0)continue;
            bool pass=true;
            for(auto a:{&Vec::x,&Vec::y,&Vec::z}) {
                Set sets(size);
                for(int i=0;i<size && pass;i++){
                    int x=i%L;
                    for(int j:{x<L-1?i+1:i-L+1,(i+L)%size}) {
                        double c=2*beta*(s[i].*a)*(s[j].*a);
                        if(c>0 && u()<-expm1(-c) && !sets.join(i,j,(i>=size-L && j<L))){
                            pass=false;break;
                        }
                    }
                }
                if(!pass)break;
            }
            ok+=pass;
        }
        return double(ok)/n;
    }
};
int main(){
    int W,H,n,seam;
    unsigned seed;
    double beta;
    cout.precision(14);
    while(cin>>H>>W>>beta>>n>>seam>>seed){
        FK s{{mt19937_64(seed)}};
        if(!seam)cout<<s.estimate(H,beta,n)<<endl;
        else s.run(H,W,beta,n,20,seam);
    }
}
