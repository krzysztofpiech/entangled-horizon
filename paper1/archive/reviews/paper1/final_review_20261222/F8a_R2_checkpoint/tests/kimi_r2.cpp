// Adapted from the sibling F8a_R1/test_kimi_r1.cpp. R2 diagnostic only.
#define main archived_certifier_main
#include "certify_qh_slab_r2.cpp"
#undef main
#include <random>
#include <iostream>
#include <iomanip>

static double exact_f(const double S[2][2], const double E[2][2]) {
    double ds=S[0][0]*S[1][1]-S[0][1]*S[1][0];
    double de=E[0][0]*E[1][1]-E[0][1]*E[1][0];
    double Delta=(S[0][0]+E[0][0])*(S[1][1]+E[1][1])-(S[0][1]+E[0][1])*(S[1][0]+E[1][0]);
    double delta=(ds-1)*(de-1);
    return 2*(std::sqrt(Delta+delta)+std::sqrt(delta))/Delta;
}

int main(){
    check_fp_environment();
    std::ofstream intervals("kimi_cos.tsv");
    intervals<<std::hexfloat;
    std::mt19937_64 gen(20261222);
    std::size_t ulp_bad=0, trig_bad=0;
    long double max_cos_ulp=0;
    for(int i=0;i<100000;++i){
        uint64_t bits=gen(); double x; std::memcpy(&x,&bits,8);
        if(std::isfinite(x)){
            if(up(x)!=std::nextafter(x,std::numeric_limits<double>::infinity())) ++ulp_bad;
            if(dn(x)!=std::nextafter(x,-std::numeric_limits<double>::infinity())) ++ulp_bad;
        }
    }
    std::uniform_real_distribution<double> ux(-20,20), uw(0,1e-8);
    for(int i=0;i<20000;++i){
        double x=ux(gen), w=uw(gen);
        Iv c=iv_cos(Iv(x,x+w));
        long double cl=std::cos((long double)x), ch=std::cos((long double)(x+w));
        // Each endpoint must be contained. Check interior extrema separately in Arb.
        if((long double)c.l>std::min(cl,ch)+1e-18L || (long double)c.h<std::max(cl,ch)-1e-18L) ++trig_bad;
        intervals<<x<<"\t"<<x+w<<"\t"<<c.l<<"\t"<<c.h<<"\n";
        long double approx=std::cos((long double)x);
        long double fl=std::cos(x);
        long double err=std::abs((fl-approx)/std::numeric_limits<double>::epsilon());
        max_cos_ulp=std::max(max_cos_ulp,err);
    }

    intervals.close(); assert(intervals);
    std::uniform_real_distribution<double> ur(-1,1);
    int accepted=0, pert_bad=0, attempts=0;
    double min_margin=1e100;
    while(accepted<10000 && attempts<200000){
        ++attempts;
        double Vc[2][2]={{1.4,0.12},{0.12,1.8}};
        double scale=1+0.015*ur(gen);
        double off=0.01*ur(gen);
        double V[2][2]={{scale*Vc[0][0],scale*Vc[0][1]+off},{scale*Vc[1][0]+off,scale*Vc[1][1]}};
        double det=V[0][0]*V[1][1]-V[0][1]*V[1][0];
        if(det<=1.000001) continue;
        Iv D[2][2];
        for(int i=0;i<2;++i)for(int j=0;j<2;++j)D[i][j]=Iv(V[i][j]-Vc[i][j]);
        double b=thermal_bbp_perturb_from_diff(Vc,D);
        if(b>=0.99) continue;
        double f=exact_f(Vc,V);
        double exact=std::sqrt(std::max(0.0,1-f));
        min_margin=std::min(min_margin,b-exact);
        if(b+2e-12<exact) ++pert_bad;
        ++accepted;
    }

    SectorBlocks blk;
    if(!load_sector_blocks("qh_slab_inputs_r2.bits",blk)) return 2;
    double pure=screen_fvdg(blk,Iv(0.0),Iv(0.0,up(2*PI_HI)));
    Iv P(0.96484375,0.9648742676), Th(2.050165323,2.050932313);
    double lb2=0,cph2=0; int N2=0;
    bool ok2=certify_fock_order0(blk,P,Th,0.22508,lb2,cph2,N2);
    FockResult r3=certify_fock_order2(blk,P,Th);

    std::cout<<std::setprecision(17);
    std::cout<<"ULP_MISMATCH="<<ulp_bad<<"\n";
    std::cout<<"TRIG_SAMPLE_FAILURE="<<trig_bad<<" MAX_STDCOS_MINUS_COSL_OVER_EPS="<<(double)max_cos_ulp<<"\n";
    std::cout<<"BBP_CASES="<<accepted<<" BBP_FAILURE="<<pert_bad<<" MIN_MARGIN="<<min_margin<<"\n";
    std::cout<<"PURE_SECTOR_LB="<<pure<<"\n";
    std::cout<<"STAGE2_OK="<<ok2<<" LB2="<<lb2<<" CENTER_LB="<<cph2<<" N2="<<N2<<"\n";
    std::cout<<"STAGE3_OK="<<r3.ok<<" LB3="<<r3.ph_lb<<" REM="<<r3.rem_total<<" TAIL="<<r3.tail_err<<" N3="<<r3.N_used<<"\n";
    bool pass=accepted==10000 && ulp_bad==0 && trig_bad==0 && pert_bad==0 && pure>0.4999999 && ok2 && r3.ok && r3.ph_lb>0.22508;
    std::cout<<(pass?"PASS\n":"FAIL\n");
    return pass?0:1;
}
