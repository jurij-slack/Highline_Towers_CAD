// Impulse Newmark correction, in the same packed coordinates as residual.cpp.
// Endpoint output, installation, K0 and physical reactions remain untouched.
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>

using namespace Eigen;
using V = Vector3d;
using M = Matrix3d;
using Vec = Map<const V>;
using Mat = Map<const Matrix<double,3,3,RowMajor>>;
using Out = Map<V>;

namespace {
struct Law {
    double L, EA;
    const double *poly;
    int np;

    int segment(double e) const {
        int p=0;
        while(p+1<np && e>poly[6*(p+1)]) ++p;
        return p;
    }
    // Cubic tensile chart and its continuous primitive, per rest metre.
    double force(double e, double *energy=nullptr) const {
        e=std::max(e,0.);
        if(EA) {
            if(energy) *energy=.5*EA*e*e;
            return EA*e;
        }
        if(e>poly[6*(np-1)]) return NAN;
        auto r=poly+6*segment(e);
        double z=e-r[0];
        if(energy) *energy=(((r[1]*z/4+r[2]/3)*z+r[3]/2)*z+r[4])*z+r[5];
        return ((r[1]*z+r[2])*z+r[3])*z+r[4];
    }
    // Average tension over the strain interval. Integrate each cubic about
    // its midpoint, never subtract two nearly equal stored energies.
    double mean(double a, double b) const {
        if(b<a) std::swap(a,b);
        if(b<=0) return 0;
        double x=std::max(0.,a);
        if(EA) return .5*EA*(x+b)*(a<0 ? b/(b-a) : 1.);
        if(a==b) return force(a);
        double sum=0;
        for(int p=segment(x); x<b; ++p) {
            auto r=poly+6*p;
            double y=std::min(b,r[6]), z=.5*(x+y)-r[0], w=y-x;
            double mid=((r[1]*z+r[2])*z+r[3])*z+r[4];
            sum+=w*(mid+w*w*(3*r[1]*z+r[2])/12);
            x=y;
        }
        return sum/(b-a);
    }
};

M skew(const V& v) {
    M s;
    s << 0,-v.z(),v.y(), v.z(),0,-v.x(), -v.y(),v.x(),0;
    return s;
}

// Rodrigues scalar coefficients as functions of squared angle.
struct Rotation {
    double u, a, b;
    M S, J;
    Rotation(const V& t) : u(t.squaredNorm()), S(skew(t)) {
        double x=sqrt(u), c;
        if(x>1e-4) {
            a=sin(x)/x;
            b=(1-cos(x))/u;
            c=(1-a)/u;
        } else {
            a=1-u/6; b=.5-u/24; c=1./6-u/120;
        }
        J=M::Identity()+b*S+c*S*S;
    }
    V arm(const V& r) const { return (M::Identity()+a*S+b*S*S)*r; }
};

// Symmetric discrete product rule for r + a S r + b S^2 r.
// D * (theta1-theta0) = arm1-arm0 to working precision.
M transport(const Rotation& p, const Rotation& q, const V& r, const V& sum) {
    double u=.5*(p.u+q.u), da, db;
    if(std::abs(q.u-p.u)>1e-6) {
        da=(q.a-p.a)/(q.u-p.u);
        db=(q.b-p.b)/(q.u-p.u);
    } else if(u<.01) {
        da=-1./6+u*(1./60+u*(-1./1680+u/90720));
        db=-1./24+u*(1./360+u*(-1./13440+u/907200));
    } else {
        double x=sqrt(u);
        da=(cos(x)-sin(x)/x)/(2*u);
        db=(.5*sin(x)/x-(1-cos(x))/u)/u;
    }
    M S=.5*(p.S+q.S);
    V c=da*S*r+.5*db*(p.S*p.S+q.S*q.S)*r;
    return c*sum.transpose()-.5*(p.a+q.a)*skew(r)
           -.5*(p.b+q.b)*(skew(S*r)+S*skew(r));
}
} // namespace

// Return twice the change to the mean restoring force, and the change to
// the mean eliminated anchor row. Optional audit [guy, interval, 5] stores
// endpoint trapezoid defect, DG defect, axial-only trapezoid defect, switch
// (+1 loading), and scalar algorithmic tension.
extern "C" int guy_step(const int *size, const double *cfg, const double *node,
    const double *guy, const double *poly, const double *q0, const double *q1,
    double *change, double *anchor, double *audit) {
    int nn=size[0], ng=size[2], ns=size[3];
    Out ground(anchor);
    ground.setZero();
    std::fill_n(change,6*nn+3*ng*(ns-1),0.);
    for(int i=0;i<ng;++i,guy+=7+3*ns) {
        int j=guy[0], k=6*j, offset=6*nn+3*i*(ns-1);
        Law law{guy[4],guy[5],poly,size[6]};
        V t0=Vec(q0+k+3), t1=Vec(q1+k+3), r=Mat(node+13*j)*Vec(guy+1);
        Rotation p(t0), q(t1);
        V a=p.arm(r), b=q.arm(r), prev0=Vec(q0+k)+a, prev1=Vec(q1+k)+b;
        M D=transport(p,q,r,t0+t1);
        for(int s=0;s<ns;++s) {
            V next0=V::Zero(), next1=V::Zero();
            int h=offset+3*s;
            if(s+1<ns) { next0=Vec(q0+h); next1=Vec(q1+h); }
            V d0=Vec(guy+7+3*s)+next0-prev0, d1=Vec(guy+7+3*s)+next1-prev1;
            double l0=d0.norm(), l1=d1.norm(), u0=0, u1=0;
            double e0=l0/law.L-1, e1=l1/law.L-1;
            double f0=law.force(e0,audit?&u0:nullptr), f1=law.force(e1,audit?&u1:nullptr);
            if(!(l0>0 && l1>0 && std::isfinite(f0+f1))) return 1;
            double mean=law.mean(e0,e1);
            V F0=f0/l0*d0, F1=f1/l1*d1, F=mean/(l0+l1)*(d0+d1);
            V diff=2*F-F0-F1;
            double oldArm=0, newArm=0;
            if(!s) {
                V weight(0,0,.5*guy[6]*cfg[0]);
                V m0=p.J.transpose()*a.cross(weight-F0);
                V m1=q.J.transpose()*b.cross(weight-F1);
                V m=D.transpose()*(weight-F);
                Out(change+k)-=diff;
                Out(change+k+3)+=2*m-m0-m1;
                if(audit) {
                    oldArm=(weight-.5*(F0+F1)).dot(b-a)-.5*(m0+m1).dot(t1-t0);
                    newArm=(weight-F).dot(b-a)-m.dot(t1-t0);
                }
            } else Out(change+h-3)-=diff;
            if(s+1<ns) Out(change+h)+=diff;
            else ground+=.5*diff;
            if(audit) {
                double dU=law.L*(u1-u0);
                *audit++=dU-.5*(F0+F1).dot(d1-d0)+oldArm;
                *audit++=dU-F.dot(d1-d0)+newArm;
                *audit++=dU-.5*(f0+f1)*(l1-l0);
                *audit++=int(e1>0)-int(e0>0);
                *audit++=mean;
            }
            prev0=next0; prev1=next1;
        }
    }
    return 0;
}
