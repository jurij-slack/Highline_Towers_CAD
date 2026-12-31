"""Validate saved CAD and exported graphs/STEP with FreeCAD's headless Python."""
import FreeCAD as App
import Part
import os, json, csv, math, collections, tempfile
from pathlib import Path
R=Path(__file__).resolve().parents[1]; E=R/'exports'
def config(n): return json.loads((R/'config'/f'{n}.json').read_text())
def rows(n):
    with (E/n).open(newline='') as f: return list(csv.DictReader(f))
def close(a,b,tol=1e-5): return abs(a-b)<=tol*max(1,abs(b))
def require(v,msg):
    if not v: raise AssertionError(msg)
checks=[]
def done(msg): checks.append(msg); print('PASS:',msg,flush=True)
g=config('geometry'); types=config('truss_types'); anchors=config('ground_anchors')
# Exercise independent hollow-tube geometry and both native and exchange formats.
with tempfile.TemporaryDirectory(prefix='highline-smoke-') as tmp:
    d=App.newDocument('CADSmoke'); s=Part.makeCylinder(25,300).cut(Part.makeCylinder(22,300)); require(s.isValid() and len(s.Solids)==1,'smoke tube')
    obj=d.addObject('Part::Feature','Tube'); obj.Shape=s; d.recompute(); d.saveAs(tmp+'/smoke.FCStd'); Part.export([obj],tmp+'/smoke.step')
    rr=Part.read(tmp+'/smoke.step'); require(rr.isValid() and len(rr.Solids)==1 and close(rr.Volume,s.Volume,1e-8),'smoke STEP'); App.closeDocument(d.Name)
    reopened=App.openDocument(tmp+'/smoke.FCStd'); require(reopened.getObject('Tube').Shape.isValid(),'smoke FCStd'); App.closeDocument(reopened.Name)
done('hollow tube, FCStd save/open, STEP export/reimport')
doc=App.openDocument(str(R/'models'/'Highline_Permarig.FCStd'))
for obj in doc.Objects:
    if hasattr(obj,'Shape'): require(not obj.Shape.isNull() and obj.Shape.isValid(),'invalid document shape '+obj.Name)
nodes={x['node_id']:tuple(float(x[k]) for k in ('x_mm','y_mm','z_mm')) for x in rows('nodes.csv')}; els=rows('elements.csv'); points={p['id']:p for p in rows('attachment_support_points.csv')}; sections={s['section_id']:s for s in rows('cross_sections.csv')}
require(len({e['element_id'] for e in els})==len(els),'duplicate element identifiers')
edges={}; graph=collections.defaultdict(set); members=collections.defaultdict(list)
for e in els:
    a,b=e['start_node'],e['end_node']; require(a in nodes and b in nodes and a!=b,'invalid node '+e['element_id']); key=tuple(sorted((a,b)))
    require(key not in edges,'duplicate structural edge: '+str((edges.get(key),e['element_id']))); edges[key]=e['element_id']
    require(close(math.dist(nodes[a],nodes[b]),float(e['geometric_length_mm']),1e-6),'element length '+e['element_id'])
    graph[a].add(b); graph[b].add(a); members[e['member_id']].append(e)
    cl=doc.getObject('CL_'+e['element_id']); require(cl is not None and len(cl.Shape.Edges)==1,'missing centreline '+e['element_id'])
    ends=[tuple(v.Point) for v in cl.Shape.Vertexes]; require(len(ends)==2 and all(any(math.dist(p,q)<1e-5 for q in ends) for p in (nodes[a],nodes[b])),'centreline endpoint '+e['element_id'])
seen=set(); stack=[next(iter(graph))]
while stack:
    a=stack.pop()
    if a not in seen: seen.add(a); stack.extend(graph[a]-seen)
require(seen==set(graph),'disconnected structural elements: '+str(len(set(graph)-seen)))
done(f'graph: {len(nodes)} nodes, {len(els)} unique elements, all elements connected')
for typ,d in types.items():
    for suffix in ('chord','brace'):
        od=d[suffix+'_od_mm']; t=d[suffix+'_wall_mm']; di=od-2*t; require(di>0,'tube wall'); p=sections[typ+'_'+suffix]
        for field,val in [('outside_diameter_mm',od),('inside_diameter_mm',di),('wall_mm',t),('area_mm2',math.pi*(od**2-di**2)/4),('Iy_mm4',math.pi*(od**4-di**4)/64),('Iz_mm4',math.pi*(od**4-di**4)/64),('J_mm4',math.pi*(od**4-di**4)/32)]: require(close(float(p[field]),val,1e-9),'section '+field)
solid_count=0; invalid=[]; max_volume_error=0
for member,es in members.items():
    if es[0]['element_type']!='beam': continue
    obj=doc.getObject(member); require(obj is not None,'missing tube '+member); shape=obj.Shape
    if not shape.isValid() or len(shape.Solids)!=1 or shape.Volume<=0: invalid.append(member)
    area=float(sections[es[0]['cross_section_id']]['area_mm2']); vol=area*sum(float(e['geometric_length_mm']) for e in es); err=abs(shape.Volume-vol)/vol; max_volume_error=max(max_volume_error,err)
    require(err<1e-6,'solid/centreline volume mismatch '+member)
    # Bounding box of an arbitrarily oriented circular cylinder, from its beam axis.
    start=nodes[es[0]['start_node']]; end=nodes[es[-1]['end_node']]; length=math.dist(start,end); rad=float(sections[es[0]['cross_section_id']]['outside_diameter_mm'])/2
    bb=shape.BoundBox
    for i,(lo,hi) in enumerate(((bb.XMin,bb.XMax),(bb.YMin,bb.YMax),(bb.ZMin,bb.ZMax))):
        u=(end[i]-start[i])/length; offset=rad*math.sqrt(max(0,1-u*u))
        require(close(lo,min(start[i],end[i])-offset,1e-5) and close(hi,max(start[i],end[i])+offset,1e-5),'tube position '+member)
    solid_count+=1
require(not invalid,'invalid tube shapes '+str(invalid))
done(f'{solid_count} individual hollow tubes valid; cross-sections and solid/centreline lengths consistent (max relative volume error {max_volume_error:.2g})')
require([(s['type'],s['length_mm']) for s in g['sections']]==[('H34V',3000),('H34V',4000),('X34V',5000)],'section stack')
for T in 'AB':
    t=g['tower_'+T]; angle=math.radians(t['rotation_deg']); c,s=math.cos(angle),math.sin(angle)
    def trans(p): return (t['position_mm'][0]+p[0]*c-p[1]*s,t['position_mm'][1]+p[0]*s+p[1]*c,t['position_mm'][2]+p[2])
    def match_point(name,p):
        x=points[name]; actual=tuple(float(x[k]) for k in ('x_mm','y_mm','z_mm')); require(math.dist(actual,p)<1e-5,'point '+name)
    z=0
    for idx,sec in enumerate(g['sections']):
        typ=sec['type']; L=sec['length_mm']; h=types[typ]['chord_spacing_mm']/2; corners=[(-h,-h),(h,-h),(h,h),(-h,h)]; prefix=f'{T}_{typ}_{int(L)}_{idx+1}'
        for i,(x,y) in enumerate(corners):
            group=members[prefix+'_Chord_'+str(i+1)]; ends={group[0]['start_node'],group[-1]['end_node']}; require(ends=={next(k for k,v in nodes.items() if math.dist(v,trans((x,y,z)))<1e-5),next(k for k,v in nodes.items() if math.dist(v,trans((x,y,z+L)))<1e-5)},'chord ends')
        z+=L
        if idx<2:
            for i,(x,y) in enumerate(corners): match_point(f'{T}_Interface_{idx+1}_Chord_{i+1}',trans((x,y,z)))
    plate=doc.getObject(T+'_Top_Anchor_Plate').Shape; require(plate.isValid() and len(plate.Solids)==1,'plate shape'); p=g['plate']; expected=math.prod(p['size_mm'])-len(p['holes_mm'])*math.pi*(p['hole_diameter_mm']/2)**2*p['size_mm'][2]; require(close(plate.Volume,expected,1e-7),'plate volume')
    for x,y in p['holes_mm']:
        centre=trans((x,y,z+p['size_mm'][2]/2)); near=trans((x+p['hole_diameter_mm']/2+0.01,y,z+p['size_mm'][2]/2)); require(not plate.isInside(App.Vector(*centre),1e-7,True) and plate.isInside(App.Vector(*near),1e-7,True),'plate hole position')
    match_point(T+'_Highline_Attachment',trans(g['highline_attachment_local_mm'][T]))
    for a in anchors:
        if a['tower']==T: match_point(a['id']+'_Tower_Attachment',trans(a['attachment_local_mm'])); match_point(a['id']+'_Ground',tuple(a['ground_mm']))
done('tower stack, chord endpoints, interface points, plate holes, configured attachments and anchors')
byid={e['element_id']:e for e in els}; ba=byid['Bungee_A']; line=byid['Dyneema_Highline']; bb=byid['Bungee_B']
require(ba['end_node']==line['start_node'] and line['end_node']==bb['start_node'],'highline connectivity')
for name in ('Bungee_A','Bungee_B'):
    e=byid[name]; require(close(float(e['unstretched_length_mm']),g['bungee']['unstretched_length_mm']) and close(float(e['geometric_length_mm']),g['bungee']['current_length_mm']),'bungee lengths'); require(close(doc.getObject(name).MaximumLength.Value,g['bungee']['maximum_length_mm']),'bungee max')
done('highline/bungee topology and independent rest, geometric and maximum lengths')
for fname,selection in [('H34V_3000.step','A_H34V_3000_1'),('H34V_4000.step','A_H34V_4000_2'),('X34V_5000.step','A_X34V_5000_3'),('tower_A.step','A_'),('tower_B.step','B_'),('truss_assembly.step','')]:
    chosen=[member for member,es in members.items() if es[0]['element_type']=='beam' and member.startswith(selection)]
    step=Part.read(str(E/fname)); require(step.isValid(),'STEP shape '+fname); extra = [doc.getObject('A_Top_Anchor_Plate')] if fname=='tower_A.step' else [doc.getObject('B_Top_Anchor_Plate')] if fname=='tower_B.step' else []
    require(len(step.Solids)==len(chosen)+len(extra),'STEP solid count '+fname); require(close(step.Volume,sum(doc.getObject(m).Shape.Volume for m in chosen)+sum(o.Shape.Volume for o in extra),1e-6),'STEP volume '+fname)
plate=Part.read(str(E/'top_plate.step')); require(plate.isValid() and len(plate.Solids)==1 and close(plate.Volume,doc.getObject('A_Top_Anchor_Plate').Shape.Volume,1e-6),'plate STEP')
centre=Part.read(str(E/'structural_centrelines.step')); require(centre.isValid() and len(centre.Edges)==len(els),'centreline STEP edges')
done('STEP reimport: each truss section, both towers, full truss assembly, plate and structural centrelines')
report={'status':'pass','checks':checks,'tube_solids':solid_count,'nodes':len(nodes),'elements':len(els),'warnings':['Bracing layout, attachment offsets, line assignments and anchor positions are provisional.','CAD validation does not establish as-built geometry or structural safety.']}
(R/'validation'/'cad_results.json').write_text(json.dumps(report,indent=2)+'\n'); App.closeDocument(doc.Name)
print('CAD VALIDATION PASS',flush=True)
