"""Equilibrium, archived passive pairs and an independent 2 ms work estimate."""
import numpy as np

from .compare import load
from .model import OUT, RUNS, prepare
from .records import save


def verification():
    rows = []
    for seed in [0,11]:
        for posture in ['hang','seat']:
            m,p = prepare(seed=seed,posture=posture,excess=0)
            q = m.q.copy()
            h = m.advance(10000,pump=p)[0]
            rows.append(dict(seed=seed,posture=posture,cell_N=h['cell_A_N'][0],
                gap_m=h['com_z_m'][0]-h['ring_z_m'][0],leash_N=h['leash_N'][0],
                seat_N=h['seat_N'][0],max_drift_m=abs(m.q-q).max(),max_speed_m_s=abs(m.v).max()))
            np.testing.assert_allclose(h['leash_N']+h['seat_N'],m.mass[-1]*m.rig.g,atol=1e-6,rtol=0.)
            np.testing.assert_allclose(m.v,0,atol=1e-7)
    save('equilibrium.csv',rows)
    for name,old in [('A0','upper_0'),('A11','upper_11'),('ascentA','ascent_0')]:
        path = OUT.parent/'results33e/runs'/f'{old}.npz'
        if not path.exists():
            print('Optional legacy comparison skipped',path)
            continue
        with np.load(path) as a,np.load(RUNS/f'{name}.npz') as b:
            x,y = a['cell'][:,:2],b['cells']
            n = min(len(x),len(y))
            np.testing.assert_array_equal(x[:n],y[:n])
            print(name,old,n,'identical A and B pairs')


def transfers():
    for name in ['B0','C0','B11','C11','early','late','lightGrip','heavyGrip','weak','ascent']:
        r,h,_ = load(name)
        sl = slice(int(r['grab']*500)-1,int(np.ceil((r['grab']+1.22*r['duration'])*500)))
        w,l = h['com_z_m'][sl],h['ring_z_m'][sl]
        def work(k,x):
            return np.trapezoid(h[k][sl],x)
        def delta(k):
            a = h[k][sl]
            return a[-1]-a[0]
        arm = work('active_N',w-l)
        on_walker = work('hand_N',w)
        on_line = -work('hand_N',l)
        seat_loss = -work('seat_N',w-l)-delta('seat_J')
        side_loss = -work('seat_y_N',h['dy'][sl])
        yield dict(case=name,arm_J=arm,arm_minus_native_J=arm-delta('pull'),
            hand_on_walker_J=on_walker,hand_on_line_J=on_line,
            hand_balance_J=on_walker+on_line+delta('grip')-delta('pull'),
            seat_balance_J=delta('cushion')-seat_loss,lateral_balance_J=delta('lateral')-side_loss,
            walker_dG_J=delta('walker_G_J'),line_dG_J=delta('line_G_J'),
            leash_dU_J=delta('leash_J'),relative_rise_m=(w-l)[-1]-(w-l)[0],
            apex_s=(np.argmax(h['com_z_m'][int(r['first']*500):int((r['first']+2.6)*500)])+
                    int(r['first']*500)+1)*.002-r['release'])


if __name__=='__main__':
    verification()
    save('transfer.csv',list(transfers()))
