// Newmark dense output and its dual in ENU. One row per microstep and tower.
#include "../fall/step.cpp"

static Vec cross(Vec a, Vec b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}
static double dot(Vec a, Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static Vec local(const Vec* basis, Vec a) {
    return {dot(basis[0],a),dot(basis[1],a),dot(basis[2],a)};
}
struct Rotation {
    Vec theta;
    double d,b,c,db,dc;
    Rotation(Vec x): theta(x) {
        double u=x.squared();
        // db, dc are time derivatives divided by theta dot theta_dot.
        if (u<.001) {
            d=1-u*(1./6-u*(1./120-u/5040));
            b=.5-u*(1./24-u*(1./720-u/40320));
            c=1./6-u*(1./120-u*(1./5040-u/362880));
            db=-1./12+u*(1./180-u/6720);
            dc=-1./60+u*(1./1260-u/60480);
        } else {
            double a=std::sqrt(u);
            d=sin(a)/a; b=(1-cos(a))/u; c=(1-d)/u;
            db=(d-2*b)/u; dc=(b-3*c)/u;
        }
    }
    Vec apply(Vec r, double p, double q) const {
        Vec s=cross(theta,r);
        return r+s*p+cross(theta,s)*q;
    }
};
struct Motion { Vec arm, theta, omega, v; };
struct Head { Vec origin, arm, x, theta, v, rate, a, angular; };
extern "C" void trajectory(int n, double dt, const Vec* basis, const Head* initial,
                           Vec* heads, Motion* motion) {
    for(int i=0;i<=n;++i,heads+=6) for(int j=0;j<2;++j) {
        const auto& h=initial[j];
        double t=i*dt;
        Vec x=h.x+h.v*t+h.a*(.5*t*t), v=h.v+h.a*t;
        Vec rate=h.rate+h.angular*t;
        Rotation R(h.theta+h.rate*t+h.angular*(.5*t*t));
        Vec arm=R.apply(h.arm,R.d,R.b), omega=R.apply(rate,R.b,R.c);
        Vec s=cross(R.theta,rate);
        Vec alpha=R.apply(h.angular,R.b,R.c)+cross(rate,s)*R.c+
            (s*R.db+cross(R.theta,s)*R.dc)*dot(R.theta,rate);
        Vec speed=cross(omega,arm);
        heads[j]=local(basis,h.origin+x+arm);
        heads[j+2]=local(basis,v+speed);
        heads[j+4]=local(basis,h.a+cross(alpha,arm)+cross(omega,speed));
        *motion++={arm,R.theta,omega,v};
    }
}
// Wrench in generalized coordinates, spatial moment and plate power.
extern "C" void dual(int count, const Vec* force, const Motion* motion, double* out) {
    for(int i=0;i<count;++i,out+=10) {
        auto m=motion[i];
        Vec f=force[i], torque=cross(m.arm,f);
        Rotation R(m.theta);
        Vec g=R.apply(torque,-R.b,R.c);
        double row[]={f.x,f.y,f.z,g.x,g.y,g.z,torque.x,torque.y,torque.z,
                      dot(f,m.v)+dot(torque,m.omega)};
        std::copy_n(row,10,out);
    }
}
