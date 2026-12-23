// Fabricated bounds. Exercise the production R2 serializer, no numerical traversal.
#define main archived_main
#include "certify_qh_slab_r2.cpp"
#undef main
int main(){
    check_fp_environment();
    const double tw=up(2*PI_HI);
    std::vector<std::vector<Leaf>> rows(2048);
    int counts[3]={};
    for(int k=0;k<2048;k++){
        int i=k/64,j=k%64;
        Iv P(i/32.,(i+1)/32.),T(tw*j/64,tw*(j+1)/64);
        auto add=[&](Box b,int method,int n,double lb){
            rows[k].push_back({b,method,lb,n});
            counts[method-1]++;
        };
        if(k==0){
            add({Iv(P.mid(),P.h),T,1,3},1,0,.24);
            add({Iv(P.l,P.mid()),T,1,2},1,0,.24);
        }else if(k==1){
            add({P,Iv(T.l,T.mid()),1,2},1,0,.24);
            add({P,Iv(T.mid(),T.h),1,3},1,0,.24);
        }else if(k>=65 && k<=69){
            const int cutoff[]={128,192,256,320,384};
            add({P,T,0,1},2,cutoff[k-65],.24);
        }else if(k==70 || k==71 || k==2047){
            add({P,T,0,1},3,k==70?288:k==71?416:352,.24);
        }else add({P,T,0,1},1,0,k==100?.23:.24);
    }
    assert(write_trace("fixture.tsv",rows,true,counts[0],counts[1],counts[2],.23));
    assert(!write_trace("absent_directory/file.tsv",rows,true,counts[0],counts[1],counts[2],.23));
}
