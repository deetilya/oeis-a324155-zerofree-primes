// A324155 positive-interval arithmetic. Compile with -O3 -std=c++20 -lmpfr -lgmp.
// All log/power enclosures and comparisons use 128-bit MPFR, directed outward.
// Doubles propose a candidate m only. No reliance on the quality of this guess.
#include <mpfr.h>
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
using U = unsigned long;
constexpr auto D=MPFR_RNDD, H=MPFR_RNDU;
struct I {
    mpfr_t a,b;
    I(){mpfr_init2(a,128); mpfr_init2(b,128);}
    I(U x):I(){mpfr_set_ui(a,x,D);mpfr_set_ui(b,x,H);}
    I(const I& x):I(){mpfr_set(a,x.a,D);mpfr_set(b,x.b,H);}
    ~I(){mpfr_clear(a);mpfr_clear(b);}
    I& operator=(const I& x){mpfr_set(a,x.a,D);mpfr_set(b,x.b,H);return *this;}
};
I operator+(const I& x,const I& y){ I z;mpfr_add(z.a,x.a,y.a,D);mpfr_add(z.b,x.b,y.b,H);return z;}
I operator-(const I& x,const I& y){ I z;mpfr_sub(z.a,x.a,y.b,D);mpfr_sub(z.b,x.b,y.a,H);return z;}
I operator*(const I& x,const I& y){
    if(mpfr_sgn(x.a)<0 || mpfr_sgn(y.a)<0) std::abort();
    I z;mpfr_mul(z.a,x.a,y.a,D);mpfr_mul(z.b,x.b,y.b,H);return z;
}
I operator/(const I& x,const I& y){
    if(mpfr_sgn(x.a)<0 || mpfr_sgn(y.a)<=0) std::abort();
    I z;mpfr_div(z.a,x.a,y.b,D);mpfr_div(z.b,x.b,y.a,H);return z;
}
I powi(const I& x,U m){
    if(mpfr_sgn(x.a)<0) std::abort();
    I z;mpfr_pow_ui(z.a,x.a,m,D);mpfr_pow_ui(z.b,x.b,m,H);return z;
}
I logint(U x){
    I z(x);int r=mpfr_log(z.a,z.a,D);mpfr_set(z.b,z.a,H);
    if (r!=0) mpfr_nextabove(z.b);
    return z;
}
bool pos(const I& x) {return mpfr_number_p(x.a) && mpfr_sgn(x.a)>0;}
const I one(1),eps=one/powi(I(2),110);
I logs[130];
double worst=1; U wb=0,wm=0,wk=0,wcol=0;
// All counts divided by P. b>=21, m>=2b implies P>2^168, q/(b-2)<2.
U verify(U b,U m,const I& v){
    if (m<2*b) return 0;
    I L=I(m)*v;
    if(!pos(L-I(100))) return 0;
    I d=powi(I(b-1)/I(b),m), c=one/I(b-2);
    I end=I(b)-eps-(I(b)+c)*d*(L+v-one);
    if(!pos(end)) return 0;
    // Persistence holds algebraically since m>=2b and log b>3.
    for (U k=1; k<b && k<=128; ++k){
        I B=(I(k)+c)*d;
        I nxt=I(k+1)-eps-(B+d)*(L+logs[k+1]-one);
        if(!pos(nxt)) continue;
        I t=L+logs[k], r=one/t;
        I start=(B-eps)*t-I(k)*(one+r+I(3)*r*r);
        I gap=I(k)+one/I(b)-eps-B*(t+one/I(b*k)-one);
        if(!pos(start) || !pos(gap)) return 0;
        const I* margins[]={&start,&gap,&nxt,&end};
        for(U i=0;i<4;i++){
            double a=mpfr_get_d(margins[i]->a,D);
            if(a<worst){worst=a;wb=b;wm=m;wk=k;wcol=i+1;}
        }
        return k;
    }
    return 0;
}
int main(int argc,char** argv){
    if(argc!=3)return 2;
    U lo=std::strtoul(argv[1],nullptr,10), hi=std::strtoul(argv[2],nullptr,10);
    if(lo<21 || hi<=lo || hi>100000001 || sizeof(U)<8)return 2;
    std::printf("MPFR %s, precision 128, one thread, range [%lu,%lu)\n",mpfr_get_version(),lo,hi);
    for(U k=1;k<=129;k++) logs[k]=logint(k);
    auto start=std::chrono::steady_clock::now();
    U good=0,fail=0,repaired=0,maxk=0;
    for(U b=lo;b<hi;b++){
        double x=std::log(double(b)), y=-std::log1p(-1.0/b), z=std::log1p(1.0/(b-2));
        double guess=2*b*x;
        for(int i=0;i<12;i++) guess=(std::log(guess*x-1)+z)/y;
        if(!(guess>=2*b && guess<1e10))return 2;
        U m=U(guess);
        I v=logint(b);
        U k=verify(b,m,v);
        if(!k){
            U old=m;
            m=old-1;k=verify(b,m,v);
            if(!k){m=old+1;k=verify(b,m,v);}
            if(k){
                ++repaired;
                std::printf("adjusted b=%lu initial=%lu verified m=%lu k=%lu\n",b,old,m,k);
            }
        }
        if(k){++good;maxk=std::max(k,maxk);}
        else {std::printf("FAIL b=%lu\n",b);if(++fail>20)return 1;}
        if((b+1)%2000000==0){std::printf("through %lu failures %lu\n",b,fail);std::fflush(stdout);}
    }
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::printf("good=%lu failures=%lu adjusted=%lu max_k=%lu seconds=%.3f\n",good,fail,repaired,maxk,elapsed);
    std::printf("least margin (rounded for display) %.12g b=%lu m=%lu k=%lu col=%lu\n",worst,wb,wm,wk,wcol);
    return fail || good!=hi-lo;
}
