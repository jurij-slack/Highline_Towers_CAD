// Reuse the archived FEM 3.1 vector, constitutive and leash definitions.
#include "../fall/step.cpp"
#include "../tapes/contact.h"

struct Control {
    double duration, incoming, leg_k, leg_start, stroke, push, rise;
    double rubber_K, rubber_tau, web_K, web_tau, gauge;
};

// Optional periodic reach for fixed-support pumping. Start extended, shorten
// at the upper turn and lengthen half a period later. The first cycle seeds
// motion from rest. Slip progressively removes load-bearing contact area.
struct Pump {
    double period, rise, limit, fade, release, delay, stroke;
};

static double ramp(double u) { return u*u*(3-2*u); }

#include "../remount/contact.h"

static void pumping(const Pump& p, const Control& c, double time, double gap,
                    double& foot, double& leg, double& speed, double* output) {
    double phase = std::fmod(std::max(0., time-p.delay), p.period);
    bool extend = phase >= .5*p.period;
    double u = std::clamp((phase-(extend ? .5*p.period : 0.))/p.rise,0.,1.);
    double reach = c.leg_start-p.stroke*(extend ? 1-ramp(u) : ramp(u));
    speed = (extend ? 1 : -1)*p.stroke*6*u*(1-u)/p.rise;
    double compression = std::max(0.,reach-gap);
    double force = std::min(p.limit, c.leg_k*compression);
    // Exact primitive including the constant-force plateau.
    double stored = force*(compression-.5*force/c.leg_k);
    double slip = std::clamp((time-p.release)/p.fade,0.,1.);
    foot = (1-ramp(slip))*force;
    leg = (1-ramp(slip))*stored;
    output[0] = reach;
    output[1] = 6*slip*(1-slip)*stored/p.fade;
}

// Piecewise constant stress per rest interval. A sliding box reaches its
// maximum with at least one edge at a knot. Examine both fractional ends.
static double gauge_peak(const double* t, int n, double width) {
    if (width <= 1) return *std::max_element(t,t+n);
    width = std::min<double>(n,width);
    int m = int(width);
    double sum = 0, peak = 0;
    for (int i=0; i<m; ++i) sum += t[i];
    for (int i=0;; ++i) {
        double edge = std::max(i ? t[i-1] : 0., i+m<n ? t[i+m] : 0.);
        peak = std::max(peak,sum+(width-m)*edge);
        if (i+m==n) break;
        sum += t[i+m]-t[i];
    }
    return peak/width;
}

// memory holds the relaxing strain of each parallel unilateral branch.
// Negative off_time means the walker has not yet left the line.
extern "C" int bounce(int count, int ring, int n, int paths, int steps, int stride,
                      double dt, double g, double offset, double length, double stiffness,
                      int start, const double* mass, const int* nodes, const Path* laws,
                      const Interval* table, Vec* q, Vec* v, double* history,
                      Vec* states, double* tensions, const Control* c, double* memory,
                      double* off_time, const Vec* heads,
                      const Pump* pump, double* drive, const double* rest,
                      int eyes, Tape* tapes, double* contact, double shear,
                      Mount* mount, double* support) {
    std::vector<Contact> prior(eyes);
    int a = count-3, b = a+1, w = b+1;
    std::vector<Vec> f(count);
    std::vector<double> field(n*paths);
    for (int t=0; t<=steps; ++t) {
        double* row = history + t*(26+7*paths+11);
        double* extra = row+26+7*paths;
        bool save = states && t%stride==0;
        if (heads) {
            q[a] = heads[0]; q[b] = heads[1];
            v[a] = heads[2]; v[b] = heads[3];
        }
        if (!mass[w]) q[w] = q[ring];
        forces(count,ring,q,f.data(),mass,g,offset,length,stiffness,row,false);
        double time = (start+t)*dt;
        double gap = q[w].z-q[ring].z;
        double foot = 0, leg = 0, speed = 0;
        double side = 0;
        if (pump) {
            bool passive = mount && mount->stage<0;
            if (passive) drive[2*t]=drive[2*t+1]=0;
            else pumping(*pump,*c,time,gap,foot,leg,speed,drive+2*t);
            if (shear>=0) {
                // Undo the inherited lateral guide (including during leash loading).
                f[w].y = -row[4];
                row[4] = 0;
                // Potential b * k_y * dy^2/2 * S(compression/0.04).
                // Its normal derivative enters both muscle work and contact.
                double dy = q[w].y-q[ring].y;
                double u = std::clamp((drive[2*t]-gap)/.04,0.,1.);
                double slip = std::clamp((time-pump->release)/pump->fade,0.,1.);
                double b = passive ? 0 : 1-ramp(slip), energy = .5*shear*dy*dy;
                foot += b*energy*6*u*(1-u)/.04;
                leg += b*energy*ramp(u);
                if (!passive) drive[2*t+1] += 6*slip*(1-slip)*energy*ramp(u)/pump->fade;
                side = -b*shear*dy*ramp(u);
                f[w].y += side;
                f[ring].y -= side;
            }
        } else if (c->incoming>0) {
            double u = std::clamp((time-c->push)/c->rise,0.,1.);
            double reach = c->leg_start+c->stroke*u*u*(3-2*u);
            if (*off_time<0 && v[w].z>0 && gap>=reach) *off_time=time;
            if (*off_time<0) {
                foot = c->leg_k*std::max(0.,reach-gap);
                leg = .5*foot*foot/c->leg_k;
                speed = c->stroke*6*u*(1-u)/c->rise;
            }
        } else if (time+1e-9*dt<c->duration) {
            double u = time/c->duration;
            foot = mass[w]*g*(1-u*u*u);
        }
        f[ring].z -= foot;
        f[w].z += foot;
        extra[0] = foot; extra[1] = leg;
        extra[2] = speed;
        extra[3] = extra[4] = extra[5] = extra[6] = 0;
        for (int j=0; j<paths; ++j) {
            const auto law = laws[j];
            bool rubber = j==0 || j==9;
            double K = rubber ? c->rubber_K : c->web_K;
            double tau = rubber ? c->rubber_tau : c->web_tau;
            Stats s{INFINITY,0,0,0,0};
            double* T = field.data()+j*n;
            int peak = 0;
            for (int i=0; i<n; ++i) {
                int k = j*(n+1)+i, lnode = nodes[k], rnode = nodes[k+1];
                Vec d = q[rnode]-q[lnode];
                double l = std::sqrt(d.squared());
                if (!(l>1e-12)) return t;
                double L = rest ? rest[j*n+i] : law.rest;
                double e = l/L-1, force = 0;
                if (e>0) {
                    int h = law.first;
                    while (h<law.last && table[h+1].x<=e) ++h;
                    if (h==law.first) s.below = 1;
                    const auto& p = table[h];
                    force = p.force(e-p.x);
                    s.elastic += L*p.energy(e-p.x);
                }
                if (K>0) {
                    double* m = memory+2*(j*n+i);
                    double target = std::max(0.,e);
                    if (start+t==0) m[0]=m[1]=target;
                    if (t) {
                        // Trapezoidal relaxation toward positive strain.
                        double r = .5*dt/tau;
                        m[0] += r/(1+r)*(target+m[1]-2*m[0]);
                        m[1] = target;
                    }
                    double x = std::max(0.,e-m[0]);
                    force += K*x;
                    extra[rubber?3:4] += .5*L*K*x*x;
                    extra[rubber?5:6] += L*K*x*x/tau;
                }
                if (force>0) {
                    Vec pull = d*(force/l);
                    f[lnode] = f[lnode]+pull;
                    f[rnode] = f[rnode]-pull;
                }
                T[i] = force;
                s.length += l;
                s.min_force = std::min(s.min_force,force);
                if (force>s.max_force) { peak=i; s.max_force=force; }
            }
            double* p = row+26+7*j;
            p[0]=s.min_force; p[1]=s.max_force; p[2]=s.length; p[3]=s.elastic;
            p[4]=s.below; p[5]=peak;
            p[6]=(j==3 || j==6 || j==7) ? gauge_peak(T,n,c->gauge/law.rest) : 0.;
        }
        for (int k=0; k<eyes; ++k) {
            int path = int(tapes[k].path);
            prior[k] = transfer(tapes[k],n,laws[path].rest,nodes+path*(n+1),
                                q,f.data(),prior[k],v,t ? dt : 0.,contact+5*t);
        }
        if (mount) remount(*mount,time,pump->release+pump->fade,t ? .5*dt : 0.,
                           row[1],q,v,f.data(),mass,w,ring,support+9*t);
        if (save) std::copy(field.begin(),field.end(),tensions);
        // Sum all collinear terminal paths, including both limiter proxies.
        extra[7] = field[0]+field[n]+field[2*n];
        extra[8] = field[10*n-1]+field[11*n-1]+field[12*n-1];
        Vec momentum{};
        double kinetic = 0, gravity = 0, walker_y = 0;
        for (int i=0; i<count; ++i) {
            bool free = i<a || (i==w && mass[w]>0);
            Vec kick = free ? f[i]*(.5*dt/mass[i]) : Vec{};
            if (t) v[i] = v[i]+kick;
            if (save) {
                states[i] = q[i];
                states[i+count] = v[i];
            }
            momentum = momentum+v[i]*mass[i];
            if (i<w) {
                kinetic += .5*mass[i]*v[i].squared();
                gravity += mass[i]*g*q[i].z;
            }
            if (i==w) {
                walker_y = v[i].y;
                row[5] = q[i].z; row[6] = v[i].z; row[7] = mass[i] ? f[i].z/mass[i] : 0.;
            }
            if (i==ring) { row[8] = q[i].z; row[9] = v[i].z; }
            if (t<steps && free) {
                v[i] = v[i]+kick;
                q[i] = q[i]+v[i]*dt;
            }
        }
        if (heads) {
            f[a] = f[a]-heads[4]*mass[a];
            f[b] = f[b]-heads[5]*mass[b];
            heads += 6;
        }
        row[10] = f[a].x; row[11] = f[a].y; row[12] = f[a].z;
        row[13] = f[b].x; row[14] = f[b].y; row[15] = f[b].z;
        row[16] = std::sqrt(f[a].squared());
        row[17] = std::sqrt(f[b].squared());
        row[18] = kinetic; row[19] = gravity;
        row[20] = momentum.x; row[21] = momentum.y; row[22] = momentum.z;
        row[23] = .5*mass[w]*(row[6]*row[6]+walker_y*walker_y);
        row[24] = mass[w]*g*row[5];
        row[25] = f[ring].z;
        extra[9] = foot*(pump || c->incoming>0 ? speed : row[6]-row[9]);
        extra[10] = foot*row[6]+side*walker_y;
        if (save) {
            states += 2*count;
            tensions += paths*n;
        }
    }
    return -1;
}
