// Total Lagrangian coordinates about one installed tower. All quantities SI.
// See Tower.pack for immutable row layouts. Trial evaluation never commits soil.
#include <Eigen/Geometry>
#include <vector>
#include <cmath>
using namespace Eigen;
using V = Vector3d;
using M = Matrix3d;
using Vec = Map<const V>;
using Mat = Map<const Matrix<double,3,3,RowMajor>>;
using Out = Map<V>;

static M crossMatrix(const V& x) {
    M s;
    s << 0,-x.z(),x.y(), x.z(),0,-x.x(), -x.y(),x.x(),0;
    return s;
}

extern "C" double evaluate(const int *size, const double *cfg, const double *node,
    const double *beam, const double *guy, const double *poly, const double *patch,
    const double *wall, const double *q, const double *load, const double *old,
    double *trial, double *r, double *result, int freeze, double *parts) {
    const auto [nn,nb,ng,ns,nc,nw,np,head,base] =
        std::array<int,9>{size[0],size[1],size[2],size[3],size[4],size[5],size[6],size[7],size[8]};
    const double g=cfg[0], kn=cfg[1], kt=cfg[2], mu=cfg[3], area=cfg[4];
    const V up(0,0,1);
    std::vector<M> R(nn), J(nn);
    double elastic=0, gravity=0, loss=0;
    std::fill_n(r,6*nn+3*ng*(ns-1),0.);
    auto add = [&](int i, const V& arm, const V& f, const V& m=V::Zero()) {
        Out(r+6*i) += f;
        Out(r+6*i+3) += m+arm.cross(f);
    };
    for(int i=0;i<nn;++i,node+=13) {
        const V t=Vec(q+6*i+3);
        double a=t.norm(), b=.5, c=1./6, d=1;
        if(a>1e-4) {
            d=sin(a)/a; b=(1-cos(a))/(a*a); c=(1-d)/(a*a);
        } else {
            d-=a*a/6; b-=a*a/24; c-=a*a/120;
        }
        M S=crossMatrix(t);
        R[i]=(M::Identity()+d*S+b*S*S)*Mat(node);
        J[i]=M::Identity()+b*S+c*S*S;
        V arm=R[i]*Vec(node+10);
        V w=node[9]*g*up;
        add(i,arm,w);
        gravity+=w.dot(Vec(q+6*i)+arm);
    }
    const V la=R[head]*Vec(cfg+5);
    add(head,la,-Vec(load));
    for(int e=0;e<nb;++e,beam+=22) {
        int i=beam[0], j=beam[1];
        V a=R[i]*Vec(beam+2), b=R[j]*Vec(beam+5);
        V x=Vec(beam+8)+Vec(q+6*j)-Vec(q+6*i)+b-a;
        double l=x.norm(), dl=l-beam[11];
        V n=x/l, t=Vec(beam+12), u=Vec(beam+15), v=t.cross(u);
        V di=R[i]*t, dj=R[j]*t, ui=R[i]*u, uj=R[j]*u, vi=R[i]*v, vj=R[j]*v;
        V h=di-n, k=dj-n;
        double sine=.5*(vi.dot(uj)-ui.dot(vj)), N=beam[18]*dl;
        V torque=(.5*beam[20]*sine)*(vi.cross(uj)-ui.cross(vj));
        V mi=beam[19]*di.cross(2*h+k)+torque, mj=beam[19]*dj.cross(2*k+h)-torque;
        V f=N*n+n.cross(mi+mj)/l, w=.5*beam[21]*g*up;
        add(i,a,w-f,mi); add(j,b,w+f,mj);
        elastic+=.5*(N*dl+beam[20]*sine*sine)+beam[19]*(h.squaredNorm()+k.squaredNorm()+h.dot(k));
        gravity+=w.dot(Vec(q+6*i)+Vec(q+6*j)+a+b);
        if(result) {
            // N, and each end's M.u, M.v, M.n and exact bending magnitude.
            *result++=N;
            for(int z=0;z<2;z++) {
                V m=z?mj:mi;
                double T=m.dot(n);
                V B=m-T*n;
                *result++=B.dot(z?uj:ui); *result++=B.dot(z?vj:vi);
                *result++=T; *result++=B.norm();
            }
        }
    }
    if(parts) { parts[0]=elastic; parts[1]=gravity; }
    for(int i=0;i<ng;++i,guy+=7+3*ns) {
        int j=guy[0], offset=6*nn+3*i*(ns-1);
        V arm=R[j]*Vec(guy+1);
        V prev=Vec(q+6*j)+arm;
        double L=guy[4], EA=guy[5];
        V w=guy[6]*g*up, F;
        for(int s=0;s<ns;s++) {
            V next=V::Zero();
            if(s+1<ns) next=Vec(q+offset+3*s);
            V x=Vec(guy+7+3*s)+next-prev;
            double l=x.norm(), strain=std::max(l/L-1,0.);
            double T=EA*strain, U=.5*T*strain;
            if(!EA) {
                if(strain>poly[6*(np-1)]) return NAN;
                int p=0;
                while(p+1<np && strain>poly[6*(p+1)]) ++p;
                auto row=poly+6*p;
                double z=strain-row[0];
                T=((row[1]*z+row[2])*z+row[3])*z+row[4];
                U=(((row[1]*z/4+row[2]/3)*z+row[3]/2)*z+row[4])*z+row[5];
            }
            F=T/l*x;
            if(!s) add(j,arm,.5*w-F);
            else Out(r+offset+3*(s-1))+=w-F;
            if(s+1<ns) Out(r+offset+3*s)+=F;
            elastic+=U*L;
            gravity+=.5*w.dot(prev+next);
            prev=next;
            if(result) *result++=T;
        }
        if(result) { Out(result+0)=F+.5*w; result+=3; }
    }
    if(parts) { parts[2]=elastic-parts[0]; parts[3]=gravity-parts[1]; }
    V force=V::Zero(), moment=V::Zero();
    for(int i=0;i<nc;i++,patch+=3,old+=4,trial+=4) {
        V arm=R[base]*Vec(patch), d=Vec(cfg+8)+Vec(q+6*base)+arm-Vec(patch);
        double z=d.z();
        Vector2d ref=Map<const Vector2d>(old), x=d.head<2>();
        if(!freeze && old[2]>0 && z<0) ref+=old[2]/(old[2]-z)*(x-ref);
        double p=freeze?(old[2]<0?-kn*z:0):kn*std::max(-z,0.);
        Vector2d shear=kt*(x-ref);
        if(freeze && old[2]>=0) shear.setZero();
        double mag=shear.norm();
        if(!freeze && mag>mu*p) shear*=mu*p/mag;
        Vector2d updated=x-shear/kt;
        double slip=(p>0 && !freeze && mag>mu*p)?(updated-ref).norm():0;
        Map<Vector2d>(trial+0)=updated;
        trial[2]=z; trial[3]=old[3]+slip;
        loss+=area*mu*p*slip;
        V f=area*V(shear.x(),shear.y(),-p);
        force+=f; moment+=arm.cross(f);
        elastic+=.5*area*(p*p/kn+shear.squaredNorm()/kt);
        if(result) *result++=p;
    }
    add(base,V::Zero(),force,moment);
    moment+=(Vec(cfg+8)+Vec(q+6*base)).cross(force);
    double gap=1e6;
    for(int s=0;s<nw;++s,wall+=18) {
        V arm[2], pos=V::Zero();
        for(int k=0;k<2;k++) {
            int i=wall[k];
            arm[k]=R[i]*Vec(wall+4+3*k);
            pos+=wall[2+k]*(Vec(q+6*i)+arm[k]-Vec(wall+4+3*k));
        }
        double x=Vec(wall+10).dot(pos)-wall[13];
        gap=std::min(gap,-x);
        if(x>0) {
            V f=wall[14]*x*Vec(wall+10);
            for(int k=0;k<2;k++) add(wall[k],arm[k],wall[2+k]*f);
            elastic+=.5*wall[14]*x*x;
            force+=f; moment+=(pos+Vec(wall+15)).cross(f);
        }
    }
    for(int i=0;i<nn;++i) {
        Out m(r+6*i+3);
        m=J[i].transpose()*m;
    }
    if(result) {
        Out(result+0)=-force; Out(result+3)=-moment;
        result[6]=gap; result[7]=elastic; result[8]=gravity; result[9]=loss;
        Out(result+10)=la+Vec(q+6*head);
    }
    return elastic+gravity;
}
