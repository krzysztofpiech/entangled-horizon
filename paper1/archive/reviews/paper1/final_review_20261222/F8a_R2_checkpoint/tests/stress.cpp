// Feed the exact R1 rectangles (17-digit round trips) to R2, independent of changed decisions.
#define main archived_main
#include "certify_qh_slab_r2.cpp"
#undef main
using namespace std;
int main(){
    check_fp_environment();
    constexpr double target=0x1.ccf6be37de93bp-3;
    SectorBlocks model;
    if(!load_sector_blocks("qh_slab_inputs_r2.bits",model))return 2;
    string tag,line;
    int method,trial,n=0;
    double z,a,b,c,d;
    getline(cin,line);
    cout<<setprecision(17)<<"tag method trial scale p_lo p_hi t_lo t_hi N lb margin pass center_or_corner remainder tail"<<endl;
    while(cin>>tag>>method>>trial>>z>>a>>b>>c>>d){
        getline(cin,line);
        if(++n>75 || method<1 || method>3)return 3;
        Iv P(a,b),T(c,d);
        double result=0,center=0,rem=0,tail=0;int cutoff=0;
        if(method==1)result=screen_fvdg(model,P,T);
        if(method==2){
            if(!certify_fock_order0(model,P,T,target,result,center,cutoff))throw runtime_error("order0");
        }
        if(method==3){
            auto r=certify_fock_order2(model,P,T);
            if(!r.ok)throw runtime_error("order2");
            center=r.corner_ph;rem=r.rem_total;tail=r.tail_err;result=r.ph_lb;cutoff=r.N_used;
        }
        assert(isfinite(result));
        cout<<tag<<" "<<method<<" "<<trial<<" "<<z<<" "<<P.l<<" "<<P.h<<" "<<T.l<<" "<<T.h<<" "<<cutoff<<" "<<result
            <<" "<<result-target<<" "<<(result>target)<<" "<<center<<" "<<rem<<" "<<tail<<endl;
    }
}
