// Untwisted samples of the angular responses resolved along total spin.
#define COLUMN_LIBRARY
#include "check_columns.cpp"
int main() {
    int H,W,n,unused;
    double beta;
    unsigned seed;
    cout.precision(14);
    while(cin>>H>>W>>beta>>n>>unused>>seed){
        Sample rng{mt19937_64(seed)};
        int size=H*W;
        vector<Vec> s(size);
        for(auto& v:s)v=rng.draw({0,0,0});
        double hist[50][4]={};
        double m2=0,perp=0,par=0;
        for(int it=-n/5;it<n;++it){
            for(int mode=0;mode<2;mode++)for(int i=0;i<size;++i){
                int x=i%H;
                Vec f=s[(i+H)%size]+s[(i+size-H)%size]
                     +(x?s[i-1]:s[i+H-1])+(x<H-1?s[i+1]:s[i-H+1]);
                double d=dot(f,f);
                s[i]=mode && d>1e-20 ? f*(2*dot(f,s[i])/d)+s[i]*(-1):rng.draw(f*beta);
            }
            if(it<0)continue;
            Vec m{},j{};
            for(auto v:s)m=m+v;
            double norm2=dot(m,m),q=norm2/(size*double(size));
            Vec axis=m*(1/sqrt(norm2));
            double edot=0,proj=0;
            for(int i=0;i<size;i++){
                Vec v=s[i],w=s[i%H==H-1?i-H+1:i+1];
                edot+=dot(v,w);
                proj+=dot(v,axis)*dot(w,axis);
                j=j+cross(v,w);
            }
            double p=dot(j,axis);
            double kp=beta*(edot-proj-beta*p*p)/size;
            double kt=beta*(edot+proj-beta*(dot(j,j)-p*p))/(2*size);
            m2+=q; perp+=kt; par+=kp;
            auto& cell=hist[min(49,int(sqrt(q)*50))];
            cell[0]++;cell[1]+=q;cell[2]+=kt;cell[3]+=kp;
        }
        cout<<m2/n<<' '<<perp/n<<' '<<par/n;
        for(auto& row:hist)for(double v:row)cout<<' '<<v;
        cout<<endl;
    }
}
