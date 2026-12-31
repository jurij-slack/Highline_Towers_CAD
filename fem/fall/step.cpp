// Kick-drift-kick with diagonal mass. All positions relative to tower A.
// Every row describes the synchronized state BEFORE advancing to the next row.
#include <algorithm>
#include <cmath>
#include <vector>

struct Vec {
    double x, y, z;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y, z+b.z}; }
    Vec operator-(Vec b) const { return {x-b.x, y-b.y, z-b.z}; }
    Vec operator*(double s) const { return {x*s, y*s, z*s}; }
    double squared() const { return x*x + y*y + z*z; }
};

struct Interval {
    double x, a, b, c, d, integral;
    double force(double u) const { return ((a*u+b)*u+c)*u+d; }
    double energy(double u) const {
        return integral + (((a*.25*u+b/3)*u+c*.5)*u+d)*u;
    }
};

struct Path {
    int first, last; // inclusive indices in the interval table
    double rest;     // individual element
};

struct Stats { double min_force, max_force, length, elastic, below; };
static_assert(sizeof(Vec)==3*sizeof(double) && sizeof(Interval)==6*sizeof(double));
static_assert(sizeof(Path)==16);

// Free cable nodes precede the two heads and COM. At a moving head replace
// the prescribed state before force assembly and account for terminal inertia.
static void forces(int count, int ring, const Vec* q, Vec* f, const double* mass,
                   double g, double offset, double length, double stiffness,
                   double* out, bool hold) {
    for (int i=0; i<count; ++i) f[i] = {0, 0, -g*mass[i]};
    int person = count-1;
    Vec d = q[person] + Vec{0,0,offset} - q[ring];
    double r = std::sqrt(d.squared());
    double stretch = std::max(0., r-length);
    double tension = stiffness * stretch;
    Vec pull = stretch>0 ? d*(tension/r) : Vec{};
    if (hold) pull.z -= mass[person]*g; // static foot preload for verification
    f[ring] = f[ring] + pull;
    f[person] = f[person] - pull;
    out[0] = r;
    out[1] = tension;
    out[2] = .5*stretch*tension;
    out[3] = -f[person].x; // horizontal guide on person
    out[4] = -f[person].y;
    f[person].x = f[person].y = 0;
}

static bool assemble(int n, int paths, const int* nodes, const Path* laws,
                     const Interval* table, const Vec* q, Vec* f, double* out,
                     double* sampled) {
    for (int j=0; j<paths; ++j) {
        const auto law = laws[j];
        Stats s{INFINITY,0,0,0,0};
        for (int i=0; i<n; ++i) {
            int k = j*(n+1)+i, a = nodes[k], b = nodes[k+1];
            Vec d = q[b]-q[a];
            double l = std::sqrt(d.squared());
            if (!(l>1e-12)) return false;
            double e = l/law.rest-1, force = 0;
            if (e>0) {
                int h = law.first;
                while (h<law.last && table[h+1].x<=e) ++h;
                if (h==law.first) s.below = 1;
                const auto& p = table[h];
                force = p.force(e-p.x);
                s.elastic += law.rest*p.energy(e-p.x);
                Vec pull = d*(force/l);
                f[a] = f[a]+pull;
                f[b] = f[b]-pull;
            }
            if (sampled) sampled[j*n+i] = force;
            s.length += l;
            s.min_force = std::min(s.min_force,force);
            s.max_force = std::max(s.max_force,force);
        }
        out[5*j] = s.min_force;
        out[5*j+1] = s.max_force;
        out[5*j+2] = s.length;
        out[5*j+3] = s.elastic;
        out[5*j+4] = s.below;
    }
    return true;
}

extern "C" int advance(int count, int ring, int n, int paths, int steps, int stride,
                       double dt, double g, double offset, double length, double stiffness,
                       int hold, const double* mass, const int* nodes, const Path* laws,
                       const Interval* table, Vec* q, Vec* v, double* history,
                       Vec* states, double* tensions, const Vec* heads) {
    int a = count-3, b = a+1, w = b+1;
    std::vector<Vec> f(count);
    for (int t=0; t<=steps; ++t) {
        double* row = history + t*(26+5*paths);
        bool save = states && t%stride==0;
        // Optional per-step pairs of positions, velocities, accelerations.
        if (heads) {
            q[a] = heads[0]; q[b] = heads[1];
            v[a] = heads[2]; v[b] = heads[3];
        }
        forces(count,ring,q,f.data(),mass,g,offset,length,stiffness,row,hold);
        if (!assemble(n,paths,nodes,laws,table,q,f.data(),row+26,save?tensions:nullptr))
            return t;
        Vec momentum{};
        double kinetic = 0, gravity = 0;
        for (int i=0; i<count; ++i) {
            bool free = i<a || i==w;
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
                row[5] = q[i].z; row[6] = v[i].z; row[7] = f[i].z/mass[i];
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
        row[23] = .5*mass[w]*row[6]*row[6];
        row[24] = mass[w]*g*row[5];
        row[25] = f[ring].z;
        if (save) {
            states += 2*count;
            tensions += paths*n;
        }
    }
    return -1;
}
