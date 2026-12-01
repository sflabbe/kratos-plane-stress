#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace Kratos::ShellContact {
using Vec = std::array<double, 3>;
using Mat = std::array<Vec, 3>;
inline Vec add(Vec a, const Vec& b) { for (int i=0;i<3;++i) a[i]+=b[i]; return a; }
inline Vec sub(Vec a, const Vec& b) { for (int i=0;i<3;++i) a[i]-=b[i]; return a; }
inline Vec scale(double a, Vec b) { for (auto& x:b) x*=a; return b; }
inline double dot(const Vec& a,const Vec& b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
inline Vec cross(const Vec& a,const Vec& b) { return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]}; }
inline double norm(const Vec& a) { return std::sqrt(dot(a,a)); }
inline bool finite(const Vec& a) { for(double x:a) if(!std::isfinite(x)) return false; return true; }
inline Vec tangent_part(const Vec& a,const Vec& n) { return sub(a,scale(dot(a,n),n)); }

struct Parameters {
    double kn; // pressure / length
    double kt; // pressure / length
    double mu;
    void Check() const {
        if(!std::isfinite(kn)||!std::isfinite(kt)||!std::isfinite(mu)||kn<=0||kt<0||mu<0||(mu>0&&kt<=0))
            throw std::invalid_argument("Invalid penalty or friction coefficient");
    }
};
enum class Branch { Open, Frictionless, Stick, Slip };
struct History { Vec plastic_slip{}; };
struct Response {
    Vec traction{}; // internal, work conjugate to relative face motion
    Mat tangent{};
    History next{}; // trial only; caller commits on accepted step
    Branch branch=Branch::Open;
    double gap=0, pressure=0, friction_work=0;
};

// Fixed normal and reference gap, no geometric stiffness or moving projection.
inline Response Evaluate(const Vec& n, double g0, const Vec& du,
                         const History& committed, const Parameters& p) {
    p.Check();
    if(!finite(n)||std::abs(norm(n)-1)>1e-10||!finite(du)||!std::isfinite(g0)||!finite(committed.plastic_slip))
        throw std::invalid_argument("Invalid reference normal, gap, motion or history");
    if(std::abs(dot(committed.plastic_slip,n))>1e-10*(1+norm(committed.plastic_slip)))
        throw std::invalid_argument("Committed slip must be tangential to fixed normal");
    Response r;
    const Vec u=tangent_part(du,n);
    r.next=committed;
    r.gap=g0+dot(du,n);
    if(r.gap>=0) {
        // Accepted open state resets the spring's reference; no traction while open.
        r.next.plastic_slip=u;
        return r;
    }
    r.pressure=-p.kn*r.gap;
    r.traction=scale(-r.pressure,n);
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) r.tangent[i][j]=p.kn*n[i]*n[j];
    if(p.mu==0) { r.branch=Branch::Frictionless; r.next.plastic_slip=u; return r; }
    const Vec trial=scale(p.kt,sub(u,committed.plastic_slip));
    const double mag=norm(trial), cap=p.mu*r.pressure;
    if(mag<=cap) {
        r.branch=Branch::Stick;
        r.traction=add(r.traction,trial);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            r.tangent[i][j]+=p.kt*((i==j?1.0:0.0)-n[i]*n[j]);
    } else {
        r.branch=Branch::Slip;
        const Vec e=scale(1.0/mag,trial), tau=scale(cap,e);
        r.traction=add(r.traction,tau);
        r.next.plastic_slip=sub(u,scale(1.0/p.kt,tau));
        r.friction_work=dot(tau,sub(r.next.plastic_slip,committed.plastic_slip));
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            // d(cap)/d(du) = -mu*kn*n; slip tangent is generally nonsymmetric.
            r.tangent[i][j]+=-p.mu*p.kn*e[i]*n[j]
                +(cap*p.kt/mag)*((i==j?1.0:0.0)-n[i]*n[j]-e[i]*e[j]);
        }
    }
    return r;
}

template<std::size_t NS,std::size_t NM> struct Sample {
    std::array<double,NS> Ns{};
    std::array<double,NM> Nm{};
    double weight=0; // physical reference overlap area, not parent-coordinate weight
    double gap=0;    // initial PHYSICAL face gap, including thickness offsets
};
template<std::size_t N> using DofVector=std::array<double,6*N>;
template<std::size_t NS,std::size_t NM> struct Assembly {
    static constexpr std::size_t nd=6*(NS+NM);
    std::array<double,nd> rhs{}; // external minus internal contribution
    std::array<std::array<double,nd>,nd> lhs{}; // minus derivative of rhs
    std::vector<Response> trial;
};
template<std::size_t N> inline void CheckShape(const std::array<double,N>& Nval) {
    double sum=0; for(double x:Nval) { if(!std::isfinite(x)||x<-1e-9||x>1+1e-9) throw std::invalid_argument("Invalid shape value"); sum+=x; }
    if(std::abs(sum-1)>1e-9) throw std::invalid_argument("Shape functions must sum to one");
}

// DOF order: all slave nodes then all master nodes, each [ux,uy,uz,rx,ry,rz].
// n points from master to slave. hs,hm are nonnegative distances toward the gap.
// Offset vectors are -hs*n (slave) and +hm*n (master).
// Caller supplies fixed reference-overlap quadrature; no segmentation is hidden here.
template<std::size_t NS,std::size_t NM>
Assembly<NS,NM> Assemble(const Vec& n, double hs, double hm, const Parameters& p,
                         const std::vector<Sample<NS,NM>>& samples,
                         const DofVector<NS+NM>& q, const std::vector<History>& old) {
    if(samples.size()!=old.size()) throw std::invalid_argument("Quadrature/history mismatch");
    p.Check();
    if(!finite(n)||std::abs(norm(n)-1)>1e-10||!std::isfinite(hs)||!std::isfinite(hm)||hs<0||hm<0)
        throw std::invalid_argument("Invalid face offsets or normal");
    for(double x:q) if(!std::isfinite(x)) throw std::invalid_argument("Nonfinite nodal motion");
    Assembly<NS,NM> a;
    constexpr std::size_t nd=Assembly<NS,NM>::nd;
    for(std::size_t k=0;k<samples.size();++k) {
        const auto& s=samples[k];
        CheckShape(s.Ns); CheckShape(s.Nm);
        if(!std::isfinite(s.weight)||s.weight<=0) throw std::invalid_argument("Nonpositive integration weight");
        std::array<Vec,nd> B{};
        for(std::size_t j=0;j<NS+NM;++j) {
            const bool slave=j<NS;
            const double coeff=slave?s.Ns[j]:-s.Nm[j-NS];
            const Vec offset=scale(slave?-hs:hm,n);
            for(int d=0;d<3;++d) {
                Vec e{}; e[d]=1;
                B[6*j+d]=scale(coeff,e);
                B[6*j+3+d]=scale(coeff,cross(e,offset));
            }
        }
        Vec du{};
        for(std::size_t i=0;i<nd;++i) du=add(du,scale(q[i],B[i]));
        const auto r=Evaluate(n,s.gap,du,old[k],p);
        for(std::size_t i=0;i<nd;++i) {
            a.rhs[i]-=s.weight*dot(B[i],r.traction);
            for(std::size_t j=0;j<nd;++j) {
                Vec cb{};
                for(int d=0;d<3;++d) cb[d]=dot(r.tangent[d],B[j]);
                a.lhs[i][j]+=s.weight*dot(B[i],cb);
            }
        }
        a.trial.push_back(r);
    }
    return a;
}
} // namespace Kratos::ShellContact
