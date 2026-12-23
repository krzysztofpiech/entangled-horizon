// Build against R1 or R2. Every intentional deviation is thread-local and restored.
#define main archived_main
#ifdef BASELINE
#include "certify_qh_slab_r1.cpp"
#else
#include "certify_qh_slab_r2.cpp"
#endif
#undef main
#include <xmmintrin.h>
#include <random>
using namespace std;
static void fp(const char* label,int flags){
    fenv_t original;fegetenv(&original);
    unsigned old=_mm_getcsr();
    if(flags==-1)fesetround(FE_DOWNWARD);
    else _mm_setcsr((old & ~0xe040u)|flags);
    unsigned actual=_mm_getcsr();
    int fr=fegetround();
    bool accepted=true;
    try{check_fp_environment();}catch(const NumericFailure&){accepted=false;}
    volatile double a=1,b=0x1p-53;
    volatile double high=a+b,low=-a-b;
    bool rn=(high==1.0&&low==-1.0);
    fesetenv(&original);_mm_setcsr(old);
    cout<<label<<" fe_RN="<<(fr==FE_TONEAREST)<<" MXCSR_controls=0x"<<hex<<(actual&0xe040)<<dec
        <<" guard_accepted="<<accepted<<" half_ulp_ties_to_one="<<rn<<" sum="<<hexfloat<<high<<" neg="<<low<<defaultfloat<<endl;
}
void diagnostics(){
    check_fp_environment();
    fp("RN",0);fp("FE_DOWNWARD",-1);fp("FTZ",0x8000);fp("DAZ",0x40);fp("FTZ_DAZ",0x8040);
    fp("SSE_up",0x4000);fp("SSE_down",0x2000);fp("SSE_zero",0x6000);
    check_fp_environment();
    double V[2][2]={{2,0},{0,2}};
    for(double x:{0.,0x1p-40,0x1p-30,0x1p-22}){
        Iv D[2][2]={{Iv(x),Iv(0)},{Iv(0),Iv(x)}};
        cout<<"BBP V=2I D="<<x<<"I ";
        try{auto r=thermal_bbp_perturb_from_diff(V,D);cout<<"UB="<<r<<endl;}
        catch(const NumericFailure& e){cout<<"NumericFailure "<<e.what()<<endl;}
    }
    SectorBlocks blk;
    assert(load_sector_blocks("test.bits",blk));
    for(double w:{0.,0x1p-45,0x1p-38,0x1p-32,0x1p-26}){
        double r=0,center=0;int n=0;
        cout<<"pilot at p=0.96065213 t=2.22283387 +/- "<<w<<" ";
        try{bool ok=certify_fock_order0(blk,Iv(.96065213-w,.96065213+w),Iv(2.22283387-w,2.22283387+w),.22508,r,center,n);
            cout<<"ok="<<ok<<" lb="<<r<<endl;}
        catch(const NumericFailure& e){cout<<"NumericFailure "<<e.what()<<endl;}
    }
    cout<<"Boundaries of supported m (dense Hermitian matrices with exact nuclear norm m)"<<endl;
    for(int m:{64,96,128,144,160,176,192,208}){
        vector<double> R(m*m);
        vector<complex<double>> C(m*m);
        // H=I-2 vv*/m, v a sign vector (or i^j). Instead scale by m
        // and use mI-2vv* to keep entries exact, then divide UB by m for display.
        for(int i=0;i<m;i++)for(int j=0;j<m;j++){
            const complex<double> phases[4]={{1,0},{0,1},{-1,0},{0,-1}};
            R[i*m+j]=(i==j?m:0)-2*((i+j)%2?-1:1);
            C[i*m+j]=double(i==j?m:0)-2.*phases[(i-j+4*m)%4];
        }
        double x=certify_real_sym_trace_norm_ub(m,R),y=certify_hermitian_trace_norm_ub(m,C);
        cout<<m<<" real/m="<<x/m<<" complex/m="<<y/m<<endl;
        assert(x>=m*m&&y>=m*m);
    }
}
int main(int argc,char**){
    cout<<setprecision(17);
    if(argc==1){diagnostics();return 0;}
    check_fp_environment();mt19937_64 g(20261222);
    auto sym=[&](){return double(int(g()%2049)-1024)/1024;};
    for(int i=0;i<6000;i++){
        int e=i%3==0?int(g()%1575)-1074:(i%3==1?0:-int(g()%60));
        auto v=[&](){return ldexp(sym(),e);};
        double a=v(),b=v(),c=v(),d=v();
        if(i%5==1)d=-a;
        if(i%5==2)d=nextafter(a,0.);
        if(i%5==3)c=b;
        for(int j:{0,1}){
            double z=j?c:0.;
            cout<<"trace "<<a<<" "<<b<<" "<<z<<" "<<d<<" ";
            try{
                double r=j?certify_hermitian_trace_norm_ub(2,{{a,0},{b,z},{b,-z},{d,0}}):
                           certify_real_sym_trace_norm_ub(2,{a,b,b,d});
                cout<<r<<"\n";
            }catch(const NumericFailure&){cout<<"REJECT\n";}
        }
    }
    for(int i=0;i<8000;i++){
        double a=2.+sym(),b=sym(),d=2.+sym();
        double scale=ldexp(1.,-int(g()%14));
        double x=sym()*scale,y=sym()*scale,z=sym()*scale;
        if(i%7==0){a=d=1.+ldexp(1.,-int(g()%50));b=0.;}
        if(i%7==1){a=1024.;b=.5;d=1./512.;z*=1./2048.;}
        if(a*d-b*b<=1.||(a+x)*(d+z)-(b+y)*(b+y)<=1.)continue;
        cout<<"bbp "<<a<<" "<<b<<" "<<d<<" "<<x<<" "<<y<<" "<<z<<" ";
        double V[2][2]={{a,b},{b,d}};Iv D[2][2]={{Iv(x),Iv(y)},{Iv(y),Iv(z)}};
        try{double r=thermal_bbp_perturb_from_diff(V,D);cout<<r<<"\n";}
        catch(const NumericFailure&){cout<<"REJECT\n";}
    }
}
