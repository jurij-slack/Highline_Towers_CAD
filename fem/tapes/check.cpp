// Straight rail at stretch 1.2. Prescribed eye motion with a known solution.
#include "../fall/step.cpp"
#include "contact.h"
#include <cassert>

int main() {
    for (double mu: {0.,.2}) {
        for (int sign: {-1,1}) {
            Vec q[6]{}, v[6]{}, f[6]{};
            int ids[]{0,1,2,3,4};
            for (int i=0;i<5;++i) q[i].x=1.2*i;
            double s = sign>0 ? .25 : 3.75;
            Tape eye{0,5,s,1000.,0.,mu,0.};
            q[5] = {1.2*s+sign*mu*.1,0,.1};
            v[5].x = sign;
            Contact old{};
            double work = 0;
            for (int i=0;i<=4000;++i) {
                double log[5]{};
                std::fill(f,f+6,Vec{});
                if (i) q[5].x += sign*.001;
                old = transfer(eye,4,1.,ids,q,f,old,v,i?.001:0.,log);
                work += log[2]+log[3];
                Vec sum{};
                for (auto force: f) sum = sum+force;
                assert(sum.squared()<1e-18);
                assert(std::abs(eye.s-s-sign*i*.001/1.2)<1e-10);
                assert(std::abs(f[5].z+100)<1e-9);
                assert(std::abs(f[5].x+sign*mu*100)<1e-9);
                assert(log[1]>=0 && std::abs(eye.loss+work)<1e-8);
                // The shared node takes the entire reaction at the knot.
                if (i==900) assert(std::abs(f[sign>0?1:3].z-100)<1e-8);
            }
            assert(std::abs(eye.loss-400*mu)<1e-8);
            assert(std::abs(eye.travel-4)<1e-8);
        }
    }
    Vec q[]{{0,0,0},{1,0,0},{1,1,0},{1.1,-.1,0}}, f[4]{}, v[4]{};
    int ids[]{0,1,2};
    double log[5]{};
    Tape eye{0,3,.2,1000.,0.,0.,0.};
    transfer(eye,2,1.,ids,q,f,{},v,1.,log);
    assert(eye.s==1 && f[1].squared()>0); // both outgoing slopes uphill
    eye.clearance = .2;
    assert(transfer(eye,2,1.,ids,q,f,{},v,1.,log).pull.squared()==0);
}
