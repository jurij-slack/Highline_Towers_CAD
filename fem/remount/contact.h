// Optional fixed-tree hand and seat at the centre material node.
// All state is caller-owned, including the hysteresis and capture clocks.
struct Mount {
    double rebound, wait, reach, speed, duration, cap, seat_k, seat_c;
    double stage, turns, bottom, grab, initial, seated, grab_speed, engage, first, grip_c;
};
static_assert(sizeof(Mount)==18*sizeof(double));

static void remount(Mount& m, double time, double released, double half,
                    double leash, const Vec* q, const Vec* v, Vec* f,
                    const double* mass, int w, int r, double* log) {
    constexpr double seat = .24;
    auto smooth = [](double x){return ramp(std::clamp(x,0.,1.));};
    double z = q[w].z-q[r].z;
    double vw = v[w].z + half*f[w].z/mass[w];
    double rel = vw - (v[r].z + half*f[r].z/mass[r]);
    if (m.grab<0 && m.seated<0 && time>=released) {
        if (m.stage==0 && leash>0) { m.stage=1; m.engage=time; }
        if (m.stage==1 && vw<-.5) m.stage=2;
        if (m.stage==2 && vw>=0) {
            m.stage=3;
            m.bottom=time;
            if (++m.turns==1) m.first=time;
        }
        if (m.stage==3 && vw<-.5) m.stage=2;
        if (m.stage==3 && m.turns==m.rebound && vw>0 && time>=m.bottom+m.wait &&
            std::sqrt((q[w]-q[r]).squared())<=m.reach && std::abs(rel)<=m.speed) {
            m.grab=time;
            m.initial=z;
            m.grab_speed=rel;
        }
    }
    if (m.grab<0 && m.seated<0) return;
    double active=0, limit=0, visc=0;
    if (m.grab>=0) {
        double u=(time-m.grab)/m.duration;
        double target=m.initial+(.36-m.initial)*smooth(u);
        // Bilateral grip permits pushing down on the web to finish the vault.
        double area=smooth(u/.08)*(1-smooth((u-1)/.22));
        limit=area*m.cap;
        active=area*std::clamp(7500*(target-z),-m.cap,m.cap);
        visc=area*m.grip_c;
        if (z>=seat && m.seated<0 && u<=1.22) m.seated=time;
    }
    double x=m.seated<0 ? 0 : std::max(0.,seat-z);
    double spring=m.seat_k*x, damping=m.seat_c*smooth(x/.025);
    // Evaluate viscosity at the synchronized velocity after the incoming
    // half kick. The slope is bounded by half*(1/mw+1/mr)*(visc+damping).
    double a=half*(1/mass[w]+1/mass[r]);
    double speed=rel, hand=0, normal=0;
    for (int i=0;i<20;++i) {
        hand=std::clamp(active-visc*speed,-limit,limit);
        normal=std::max(0.,spring-damping*speed);
        double next=rel+a*(hand+normal);
        if (std::abs(next-speed)<1e-13) break;
        speed=next;
    }
    f[w].z+=hand+normal;
    f[r].z-=hand+normal;
    log[0]=hand;
    log[1]=normal;
    log[2]=.5*spring*x;
    log[3]=active*speed;
    log[4]=(active-hand)*speed;
    log[5]=(spring-normal)*speed;
    log[6]=active;
    // Smooth lateral seat resistance. No constraint or positional reset.
    double cy=.4*m.seat_c*smooth(normal/300.);
    double lateral=(v[w].y-v[r].y+half*(f[w].y/mass[w]-f[r].y/mass[r]))/(1+a*cy);
    log[7]=-cy*lateral;
    log[8]=cy*lateral*lateral;
    f[w].y+=log[7];
    f[r].y-=log[7];
}
