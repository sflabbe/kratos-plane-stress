#include "fixed_face_penalty.h"
#include <iostream>
#include <stdexcept>
using namespace Kratos::ShellContact;
void check(bool b,const char* msg) { if(!b) throw std::runtime_error(msg); }
void near(double a,double b,double tol=1e-10) { if(std::abs(a-b)>tol) {std::cerr<<a<<" != "<<b<<'\n';throw std::runtime_error("numeric mismatch");} }
int main() {
    const Vec n{0,0,1}; const Parameters p{2,1,0.3}; History virgin;
    auto op=Evaluate(n,0,{0.4,0,0.1},virgin,p); check(op.branch==Branch::Open,"open"); near(norm(op.traction),0);
    auto st=Evaluate(n,0,{0.01,0,-0.1},virgin,p); check(st.branch==Branch::Stick,"stick"); near(st.pressure,0.2); near(st.traction[0],0.01);
    auto sl=Evaluate(n,0,{0.4,0,-0.1},virgin,p); check(sl.branch==Branch::Slip,"slip"); near(sl.traction[0],0.06); near(sl.next.plastic_slip[0],0.34); near(sl.friction_work,0.0204); near(norm(virgin.plastic_slip),0);
    auto rev=Evaluate(n,0,{-0.4,0,-0.1},sl.next,p); near(rev.traction[0],-0.06); check(rev.friction_work>=0,"dissipation");
    auto re=Evaluate(n,0,{0.4,0,-0.1},op.next,p); near(re.traction[0],0);
    // Smooth-branch FD for the entire local traction map at fixed committed state.
    for(const Vec d: {Vec{0.01,0.02,-0.1},Vec{0.4,0.3,-0.1},Vec{0.4,0.3,0.1}}) {
        auto r=Evaluate(n,0,d,virgin,p);
        for(int j=0;j<3;++j) { auto plus=d,minus=d; plus[j]+=1e-7;minus[j]-=1e-7;
            auto a=Evaluate(n,0,plus,virgin,p),b=Evaluate(n,0,minus,virgin,p);
            for(int i=0;i<3;++i) near((a.traction[i]-b.traction[i])/2e-7,r.tangent[i][j],1e-8);
        }
    }
    // One 10x10 interface under uniform motion; quadrature exact for constant traction.
    using S=Sample<4,4>; S s{{.25,.25,.25,.25},{.25,.25,.25,.25},100,0};
    std::vector<S> points{s}; std::vector<History> old(1); DofVector<8> q{};
    for(int a=0;a<4;++a){q[6*a]=.01;q[6*a+2]=-.1;}
    auto r=Assemble(n,1,2,p,points,q,old);
    double fx=0,fz=0,my=0,fxm=0,fzm=0,mym=0;
    for(int a=0;a<4;++a) {fx+=r.rhs[6*a];fz+=r.rhs[6*a+2];my+=r.rhs[6*a+4];fxm+=r.rhs[6*(a+4)];fzm+=r.rhs[6*(a+4)+2];mym+=r.rhs[6*(a+4)+4];}
    near(fx,-1);near(fz,20);near(fxm,1);near(fzm,-20);near(my,1);near(mym,2);
    // Analytic partial-overlap scaling, with externally supplied area.
    for(double fraction:{.75,.5,.25}) {points[0].weight=100*fraction;auto t=Assemble(n,1,2,p,points,q,old);near(t.rhs[2],r.rhs[2]*fraction);}
    points[0].weight=100;
    // Complete assembled tangent, all 48 columns including rotations, stick and slip.
    for(double ux:{.01,.4}) {
        for(int a=0;a<4;++a) q[6*a]=ux;
        auto base=Assemble(n,1,2,p,points,q,old);
        for(int j=0;j<48;++j){auto a=q,b=q;a[j]+=1e-7;b[j]-=1e-7;auto ra=Assemble(n,1,2,p,points,a,old),rb=Assemble(n,1,2,p,points,b,old);for(int i=0;i<48;++i) near(-(ra.rhs[i]-rb.rhs[i])/2e-7,base.lhs[i][j],1e-6);}
    }
    // Rigid coordinate rotation of point response (cyclic proper rotation).
    auto rotate=[](Vec x){return Vec{x[2],x[0],x[1]};};
    Vec d{.4,.3,-.1};auto ra=Evaluate(n,0,d,virgin,p),rb=Evaluate(rotate(n),0,rotate(d),virgin,p);
    near(norm(sub(rotate(ra.traction),rb.traction)),0);
    // Positive initial physical gap; offsets enter normal gap before kernel call.
    auto gap=Evaluate(n,.2,{0,0,-.1},virgin,{2,0,0});check(gap.branch==Branch::Open,"clearance");
    auto closure=Evaluate(n,.2,{0,0,-.3},virgin,{2,0,0});near(closure.pressure,.2);
    // Disjoint pair has no quadrature and no mechanical contribution.
    auto empty=Assemble<4,4>(n,1,2,p,{},q,{});for(double x:empty.rhs)near(x,0);
    std::cout<<"PASS: open, stick, slip, reversal, recontact, yield cap, local and 48-DOF FD, action-reaction, offset moments, area scaling, covariance, clearance, empty pair\n";
}
