// Limited walk. No full coverage claim. R2 arithmetic is included unmodified.
#define main unused_r2_main
#include "certify_qh_slab_r2.cpp"
#undef main
#include <tuple>
#include <map>
using namespace std;
constexpr double target=0x1.ccf6be37de93bp-3;
struct State {Iv p,t; int root,depth; uint64_t path;};
struct Record {State b; int method,N; double lb;};
static SectorBlocks blk;
static vector<Record> first;
static map<pair<int,uint64_t>,pair<int,double>> memo;
static int n1,n2,n3,frontier,failures;
static void emit(string tag, Record r) {
    auto b=r.b;
    cout<<tag<<" "<<b.root<<" "<<b.path<<" "<<b.depth<<" "<<r.method<<" "<<r.N<<" "<<r.lb
        <<" "<<(r.lb-target)<<" "<<b.p.l<<" "<<b.p.h<<" "<<b.t.l<<" "<<b.t.h<<endl;
}
static void walk(State b, bool cheap, string tag="",double p=0,double t=0){
    Iv P=b.p,T=b.t;
    if(++n1>2000000 || b.depth>35) throw runtime_error("walk budget");
    auto key=make_pair(b.root,b.path);
    int dir=0;
    double m=0;
    if(!cheap && memo.count(key)){
        tie(dir,m)=memo[key];
    }else{
        double lb=screen_fvdg(blk,P,T);
        if(lb>target) {
            Record k{b,1,0,lb};
            if(cheap)first.push_back(k);else emit(tag,k);
            return;
        }
        if(P.l==0||P.h==1){
            dir=1;m=P.l==0?P.h*.25:1-(1-P.l)*.25;
        }else if(point_fvdg_heuristic(blk,P.mid(),T.mid())>target+.002 && b.depth<20){
            dir=P.wid()*12>=T.wid()?1:2;
        }else{
            if(cheap){++frontier;return;}
            if(++n2>400)throw runtime_error("S2 budget");
            double lb2=0,cph=0;int N=0;
            bool ok=certify_fock_order0(blk,P,T,target,lb2,cph,N);
            if(ok&&isfinite(lb2)&&lb2>target){emit(tag,{b,2,N,lb2});return;}
            if(b.depth>=26)throw runtime_error("depth");
            if(ok && cph-target<.002 && P.wid()<=.004 && T.wid()<=.08){
                if(++n3>120)throw runtime_error("S3 budget");
                auto r=certify_fock_order2(blk,P,T);
                if(r.ok&&isfinite(r.ph_lb)&&r.ph_lb>target){emit(tag,{b,3,r.N_used,r.ph_lb});return;}
                if(P.wid()<1e-8&&T.wid()<1e-7)throw runtime_error("width");
                dir=(r.ok && (r.rem_p_contrib>0||r.rem_t_contrib>0)?
                      r.rem_p_contrib>=r.rem_t_contrib:P.wid()*20>=T.wid())?1:2;
            }else dir=P.wid()*15>=T.wid()?1:2;
        }
        if(!m)m=(dir==1?P:T).mid();
        if(!cheap)memo[key]={dir,m};
    }
    State lo=b,hi=b;
    lo.depth++;hi.depth++;lo.path*=2;hi.path=lo.path+1;
    if(dir==1){lo.p=Iv(P.l,m);hi.p=Iv(m,P.h);}else{lo.t=Iv(T.l,m);hi.t=Iv(m,T.h);}
    if(cheap){walk(lo,true);walk(hi,true);}
    else walk((dir==1?p:t)<m?lo:hi,false,tag,p,t);
}
int main(){
    check_fp_environment();if(!load_sector_blocks("qh_slab_inputs_r2.bits",blk))return 2;
    double tw=up(2*PI_HI);
    vector<State> roots;
    for(int i=0;i<32;i++)for(int j=0;j<64;j++)
        roots.push_back({Iv(i/32.,(i+1)/32.),Iv(tw*j/64,tw*(j+1)/64),i*64+j,0,1});
    cout<<setprecision(17)<<"tag root path depth method N lb margin p_lo p_hi t_lo t_hi"<<endl;
    for(auto b:roots)walk(b,true);
    sort(first.begin(),first.end(),[](auto a,auto b){return a.lb<b.lb;});
    for(int i=0;i<10;i++)emit("early"+to_string(i),first.at(i));
    cerr<<"cheap checked="<<n1<<" approved="<<first.size()<<" stopped_before_Fock="<<frontier<<endl;
    assert(2*(first.size()+frontier)==n1+roots.size());
    ifstream seeds("seeds.txt");string tag;double p,t,old;
    while(seeds>>tag>>p>>t>>old){
        int root=int(32*p)*64+int(64*t/tw);
        try{walk(roots.at(root),false,tag,p,t);}
        catch(const NumericFailure& e){++failures;cerr<<tag<<" "<<e.what()<<endl;}
    }
    cerr<<"S2="<<n2<<" S3="<<n3<<" failures="<<failures<<endl;
    return failures>0;
}
