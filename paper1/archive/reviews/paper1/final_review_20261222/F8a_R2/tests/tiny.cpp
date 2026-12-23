// Sweep all negative powers of two to the smallest binary64 subnormal.
// Each interval bound is tested against exact BBP at several points inside it.
#define main archived_main
#include "certify_qh_slab_r2.cpp"
#undef main
int main(){
    check_fp_environment();
    const double V[2][2]={{2,0},{0,2}};
    std::cout << std::setprecision(17);
    auto test=[&](double x,double y,double z, double radius){
        Iv D[2][2]={{Iv(x-radius,x+radius),Iv(y-radius,y+radius)},
                    {Iv(y-radius,y+radius),Iv(z-radius,z+radius)}};
        double b=thermal_bbp_perturb_from_diff(V,D);
        assert(std::isfinite(b) && b>=0 && b<=1);
        auto emit=[&](double a,double c,double d){
            std::cout<<"bbp 2 0 2 "<<a<<" "<<c<<" "<<d<<" "<<b<<"\n";
        };
        emit(x,y,z);
        if(radius>0){
            assert(b>0);
            for(double a:{-radius,radius})for(double c:{-radius,radius})
                for(double d:{-radius,radius})emit(a,c,d);
        }
    };
    test(0.,0.,0.,0.);
    for(int e=-1;e>=-1074;--e){
        double h=std::ldexp(1.,e);
        test(h,0,h,0);test(-h,0,-h,0);test(h,0,-h,0);test(0,h,0,0);
        test(0,0,0,h);
    }
}
