// Massless eye. The node on the backup is material conforming. Main pitch
// is in rest metres, distance and Coulomb work use deformed metres.
struct Tape {
    double path, backup, s, k, clearance, mu, fixed;
    double travel, loss, peak, knots;
};
static_assert(sizeof(Tape)==11*sizeof(double));

static double dot(Vec a, Vec b) { return a.x*b.x+a.y*b.y+a.z*b.z; }

struct Contact {
    int a, b;
    double fraction, normal;
    Vec pull;

    double power(const Vec* v) const {
        return dot(pull,v[a]*(1-fraction)+v[b]*fraction);
    }
};

// A single local return, continuing along the same direction through knots.
// No jumps to a remote segment. Stop at an outer path end.
static Contact transfer(Tape& eye, int n, double pitch, const int* ids,
                        const Vec* q, Vec* f, const Contact& prior,
                        const Vec* v, double dt, double* log) {
    double old = eye.s, travel = 0;
    int i = std::min(int(old/pitch), n-1), direction = 0;
    // Roundoff in (k*pitch)/pitch can put a vertex just to its left.
    if (i<n-1 && old==(i+1)*pitch) ++i;
    for (;;) {
        int a = ids[i], b = ids[i+1], j = int(eye.backup);
        Vec edge = q[b]-q[a];
        double length = std::sqrt(edge.squared());
        double u = std::clamp(eye.s/pitch-i,0.,1.);
        Vec r = q[j]-(q[a]+edge*u);
        double p = dot(r,edge)/length;
        Vec radial = r-edge*(p/length);
        double h = std::sqrt(radial.squared());
        double c = eye.clearance;
        double bound = std::max(eye.mu*h,std::sqrt(std::max(0.,c*c-h*h)));
        int sign = p>0 ? 1 : -1;
        double move = std::abs(p)-bound;
        if (dt && !eye.fixed && move>1e-14 && (!direction || direction==sign)) {
            double left = (sign>0 ? 1-u : u)*length;
            if (move<left) {
                travel += move;
                eye.s += sign*move*pitch/length;
                u += sign*move/length;
                r = r-edge*(sign*move/length);
            } else if (left>0 || (i+sign>=0 && i+sign<n)) {
                travel += left;
                eye.s = pitch*(i+(sign>0));
                if (i+sign>=0 && i+sign<n) {
                    if (left>1e-13) ++eye.knots;
                    i += sign;
                    direction = sign;
                    continue;
                }
                u = sign>0;
                r = q[j]-q[ids[sign>0?n:0]];
            }
        } else if (dt && !eye.fixed && !direction && u<1e-14 && i>0) {
            // At a knot the left element may allow descent even when
            // the right derivative is inside the friction cone.
            direction = -1;
            --i;
            continue;
        }
        double d = std::sqrt(r.squared());
        double stretch = std::max(0.,d-c);
        double force = eye.k*stretch;
        double scale = force>0 ? force/d : 0.;
        Contact now{a,b,u,h*scale,r*scale};
        f[a] = f[a]+now.pull*(1-u);
        f[b] = f[b]+now.pull*u;
        f[j] = f[j]-now.pull;
        eye.peak = std::max(eye.peak,force);
        eye.travel += travel;
        double loss = .5*eye.mu*(prior.normal+now.normal)*travel;
        eye.loss += loss;
        log[0] += .5*stretch*force;
        log[1] += loss;
        // Incoming v is the half-step drift velocity, including at a crossing.
        log[2] += .5*dt*(prior.power(v)+now.power(v));
        log[3] -= .5*dt*dot(prior.pull+now.pull,v[j]);
        log[4] = std::max(log[4],force);
        return now;
    }
}
