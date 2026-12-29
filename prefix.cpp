// Small-displacement Euclidean projection in cumulative variables.
// Height i becomes h[i]+x[i+1]-x[i]. Only similarly directed constraints
// can bind consecutively when |x|<=0.1 and |diff(h)|<0.5. Detect any
// unexpected mixed blocks explicitly. Both endpoint prefixes are fixed.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
struct Block {int start, mode; double left, right;};
extern "C" int project(int n,const double* h,double *x) {
    static thread_local std::vector<Block> stack;
    stack.resize(n+1);
    x[0]=x[n]=0;
    int m=0;
    for(int i=0;i<=n;++i){
        Block b{i,0,x[i],x[i]};
        while(m){
            auto& a=stack[m-1];
            double d=h[b.start-1]+b.left-a.right;
            if(d>=0 && d<=1) break;
            int mode=(d<0)?-1:1;
            if((a.mode && mode!=a.mode)||(b.mode&&mode!=b.mode)) return -1;
            double gap=d-(mode==1);
            double move=(a.start==0)?0.:((i==n)?gap:gap*double(i+1-b.start)/double(i+1-a.start));
            b=Block{a.start,mode,a.left+move,b.right+(move-gap)};
            --m;
        }
        stack[m++]=b;
    }
    for(int j=0;j<m;++j){
        const auto &b=stack[j];
        if(!b.mode) continue;
        int end=(j+1==m)?n:stack[j+1].start-1;
        double v=b.left;
        x[b.start]=v;
        for(int i=b.start;i<end;++i){
            v+=(b.mode==1)-h[i];
            x[i+1]=v;
        }
    }
    x[0]=x[n]=0;
    return m;
}
// Project onto nonnegative vectors with total mass eta, via Newton steps.
// Start at a feasible lower threshold. Recompute from scratch if needed.
extern "C" double simplex(int n, double *a, double eta) {
    double th=-2.0*eta/n;
    for(int it=0;it<55;++it){
        double s=0; int c=0;
        for(int i=0;i<n;++i){
            double v=a[i]-th;
            s+=std::max(v,0.0);c+=(v>0);
        }
        if(!c) {th=*std::max_element(a,a+n)-eta; continue;}
        if(std::abs(s-eta)<3.e-13*eta || (s-eta)/c==0) break;
        double next=th+(s-eta)/c;
        if(th==next) break;
        th=next;
    }
    for(int i=0;i<n;++i)a[i]=std::max(a[i]-th,0.);
    return th;
}
