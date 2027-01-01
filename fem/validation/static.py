"""Static inverse problems and uncertainty around the proposed installation."""
from .rig import ENDS, RING, tree, fit_scale, fit_cut
from .records import save


def reconstruction():
    scaled = fit_scale()
    nominal = tree().solve(ENDS)[0]['cut_m']
    rows = []
    def evaluate(label, cut=None, **kw):
        rig = tree(**kw)
        mass = rig.c['walker_kg']
        if cut is None:
            cut = rig.solve(ENDS)[0]['cut_m']
        row = dict(case=label, scale=kw.get('scale',1), mass_kg=mass-RING,
                   assembly_kg=rig.c['assembly_kg'], main_m=cut,
                   backup_m=cut*(1+rig.c['backup_extra']))
        for prefix,weight in [('empty',RING),('loaded',mass)]:
            rig.c['walker_kg'] = weight
            s = rig.solve(ENDS,cut)[0]
            section = s['sections']
            values = dict(cell_N=s['axial_N'][0], sag_m=s['sag_m'],
                          bungee_m=section['end_A']['length_m'],
                          extension_m=section['end_A']['length_m']-rig.bungee.rest_m,
                          outer_m=section['outer_A']['length_m'],
                          backup_m=section['loop_A']['length_m'],
                          centre_m=section['centre']['length_m'],
                          residual_N=s['nodal_residual_N'],closure_m=s['closure_m'])
            row.update({prefix+'_'+k:v for k,v in values.items()})
        rows.append(row)
    evaluate('chart')
    evaluate('long',fit_cut(),preload=200)
    evaluate('soft',scale=scaled)
    for p in (1390,1530):
        evaluate(f'set_{p}',preload=p)
    for mass in (73,75):
        evaluate(f'mass_{mass}',nominal,mass=mass)
        evaluate(f'soft_{mass}',mass=mass,scale=scaled)
    for assembly in (2.,3.5):
        evaluate(f'end_{assembly}',nominal,assembly=assembly)
    for extra in (.015,.04):
        evaluate(f'loop_{extra}',nominal,extra=extra)
    for delta in (-.01,.01):
        evaluate(f'cut_{delta}',nominal+delta)
    for factor in (.8,.85,.9,.95):
        evaluate(f'scale_{factor}',scale=factor)
    save('static.csv', rows)
    return rows


if __name__ == '__main__':
    reconstruction()
