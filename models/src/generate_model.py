"""FreeCAD batch generator. All dimensional inputs are in ../config/*.json."""
import FreeCAD as App
import Part
import os, sys, json, math, csv, traceback
if os.environ.get('HIGHLINE_VIEW') == '1':
    import FreeCADGui
    FreeCADGui.showMainWindow()
    import os, sys, json, math, csv, traceback

ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def read(name):
    with open(os.path.join(ROOT,'config',name+'.json')) as f: return json.load(f)
g=read('geometry'); types=read('truss_types'); anchors=read('ground_anchors')
if g['highline']['sag_mm'] != 0:
    raise ValueError('Nonzero highline sag is not implemented')
if not 0 < g['bungee']['current_length_mm'] <= g['bungee']['maximum_length_mm']:
    raise ValueError('Invalid current bungee length')
V=App.Vector
doc=App.newDocument('Highline_Permarig')
def group(name,parent=None):
    o=doc.addObject('App::DocumentObjectGroup',name); o.Label=name.replace('_',' ')
    if parent: parent.addObject(o)
    return o
def feature(name,shape,parent,color=None):
    o=doc.addObject('PartDesign::Feature',name); o.Label=name; o.Shape=shape; parent.addObject(o)
    if App.GuiUp and color: o.ViewObject.ShapeColor=color; o.ViewObject.LineColor=color
    if name.startswith('CL_'): centre_objects.append(o)
    return o
def vector(p): return V(*p)
def add(a,b): return tuple(a[i]+b[i] for i in range(3))
def transform(t,p):
    a=math.radians(t['rotation_deg']); x,y,z=p; c,s=math.cos(a),math.sin(a)
    return add(t['position_mm'],(x*c-y*s,x*s+y*c,z))
def tube(a,b,od,wall):
    a,b=vector(a),vector(b); d=b-a; l=d.Length
    return Part.makeCylinder(od/2,l,a,d).cut(Part.makeCylinder(od/2-wall,l,a,d))
def line(a,b): return Part.makeLine(vector(a),vector(b))
def point(p): return Part.Vertex(vector(p))
parameters=group('Parameters'); meta=doc.addObject('App::FeaturePython','Configuration'); parameters.addObject(meta)
meta.addProperty('App::PropertyString','Source','Configuration'); meta.Source='config/*.json; regenerate to apply changes'
references=group('Reference_Geometry'); points_group=group('Ground_Anchor_Points',references)
def axes(name, tower):
    gr=group(name,references); origin=transform(tower,(0,0,0))
    for axis,tip,color in [('X',(1000,0,0),(1.0,0.2,0.2)),('Y',(0,1000,0),(0.2,0.8,0.2)),('Z',(0,0,1000),(0.2,0.4,1.0))]:
        feature(name+'_'+axis,line(origin,transform(tower,tip)),gr,color)
axes('Global_Coordinate_System',{'position_mm':[0,0,0],'rotation_deg':0})
for tower_id in 'AB': axes('Tower_'+tower_id+'_Coordinate_System',g['tower_'+tower_id])
centres=group('Structural_Centreline_Model'); centre_towers={i:group('Centre_Tower_'+i,centres) for i in 'AB'}; centre_cables=group('Centre_Cables',centres)
centre_objects=[]
solids=[]; tower_solids={'A':[],'B':[]}; section_solids={}; plate_objects=[]; nodes={}; elements=[]; point_rows=[]; section_props={}
def node(p):
    key=tuple(round(float(x),6) for x in p)
    if key not in nodes: nodes[key]='N%05d'%(len(nodes)+1)
    return nodes[key]
def element(eid,a,b,kind,section,material,connection='rigid_welded',rest=None,pret=None,model=None,member=None):
    na,nb=node(a),node(b); length=math.dist(a,b)
    if length<1e-7: raise ValueError('zero length '+eid)
    elements.append([eid,na,nb,kind,section,material,length,rest,pret,connection,model,member or eid])
def mark(name,p,parent,kind):
    feature(name,point(p),parent); node(p); point_rows.append([name,kind,*p])
def record_section(key,od,t):
    di=od-2*t; area=math.pi/4*(od**2-di**2); inertia=math.pi/64*(od**4-di**4)
    section_props[key]=[key,od,di,t,area,inertia,inertia,2*inertia]
def member(name,a,b,od,wall,mat,sec,parent,collect,color):
    shape=tube(a,b,od,wall)
    if not shape.isValid() or shape.Volume<=0: raise ValueError('invalid tube '+name)
    obj=feature(name,shape,parent,color); obj.addProperty('App::PropertyString','MaterialId'); obj.MaterialId=mat
    obj.addProperty('App::PropertyString','SectionId'); obj.SectionId=sec
    collect.append(obj); solids.append(obj); record_section(sec,od,wall)
    return obj
for T in 'AB':
    t=g['tower_'+T]; tower=group('Tower_'+T); base=group('Base_Reference_'+T,tower); attach=group('Attachment_Points_'+T,tower); co=centre_towers[T]
    mark(T+'_Base_Centre',transform(t,(0,0,0)),base,'base_centre')
    plane=Part.makePlane(350,350,V(-175,-175,0)); plane.Placement=App.Placement(vector(t['position_mm']),App.Rotation(V(0,0,1),t['rotation_deg'])); feature(T+'_Support_Plane',plane,base)
    zbase=0; top_chords=[]
    for si,spec in enumerate(g['sections']):
        typ=spec['type']; L=spec['length_mm']; d=types[typ]; h=d['chord_spacing_mm']/2; corners=[(-h,-h),(h,-h),(h,h),(-h,h)]
        prefix=T+'_'+typ+'_'+str(int(L))+'_'+str(si+1); sg=group(prefix,tower); cg=group(prefix+'_Main_Chords',sg); dg=group(prefix+'_Diagonal_Braces',sg); hg=group(prefix+'_Transverse_Braces',sg)
        local=[]; section_solids[prefix]=local
        inset=d['end_inset_mm']; n=max(1,round((L-2*inset)/d['pitch_mm'])); zs=[inset+(L-2*inset)*i/n for i in range(n+1)]
        zlevels=sorted(set([0,L]+zs))
        for ci,(x,y) in enumerate(corners):
            a=transform(t,(x,y,zbase)); b=transform(t,(x,y,zbase+L)); name=prefix+'_Chord_'+str(ci+1)
            member(name,a,b,d['chord_od_mm'],d['chord_wall_mm'],typ+'_chord',typ+'_chord',cg,local,(0.7,0.72,0.76) if typ=='H34V' else (0.45,0.62,0.8))
            for j,(za,zb) in enumerate(zip(zlevels,zlevels[1:])):
                aa=transform(t,(x,y,zbase+za)); bb=transform(t,(x,y,zbase+zb)); eid=name+'_seg_'+str(j+1); element(eid,aa,bb,'beam',typ+'_chord',typ+'_chord',member=name); feature('CL_'+eid,line(aa,bb),co)
            if si==0: mark(T+'_Base_Chord_'+str(ci+1),a,base,'base_chord')
            if si==len(g['sections'])-1: top_chords.append(b)
        for face in range(4):
            x1,y1=corners[face]; x2,y2=corners[(face+1)%4]
            for j in range(n):
                flip=(j+face)%2; p=(x1,y1) if not flip else (x2,y2); q=(x2,y2) if not flip else (x1,y1)
                a=transform(t,(*p,zbase+zs[j])); b=transform(t,(*q,zbase+zs[j+1])); name=prefix+'_Diagonal_F%d_%02d'%(face+1,j+1)
                member(name,a,b,d['brace_od_mm'],d['brace_wall_mm'],typ+'_brace',typ+'_brace',dg,local,(0.7,0.72,0.76) if typ=='H34V' else (0.45,0.62,0.8)); element(name,a,b,'beam',typ+'_brace',typ+'_brace'); feature('CL_'+name,line(a,b),co)
            for j,z in enumerate((zs[0],zs[-1])):
                a=transform(t,(x1,y1,zbase+z)); b=transform(t,(x2,y2,zbase+z)); name=prefix+'_End_F%d_%d'%(face+1,j+1)
                member(name,a,b,d['brace_od_mm'],d['brace_wall_mm'],typ+'_brace',typ+'_brace',hg,local,(0.7,0.72,0.76)); element(name,a,b,'beam',typ+'_brace',typ+'_brace'); feature('CL_'+name,line(a,b),co)
        tower_solids[T].extend(local); zbase+=L
        if si<2:
            ig=group(T+'_Interface_0'+str(si+1),tower)
            for ci,(x,y) in enumerate(corners): mark(T+'_Interface_%d_Chord_%d'%(si+1,ci+1),transform(t,(x,y,zbase)),ig,'section_interface')
    size=g['plate']['size_mm']; rot=App.Rotation(V(0,0,1),t['rotation_deg']); origin=vector(transform(t,(-size[0]/2,-size[1]/2,zbase)))
    plate=Part.makeBox(*size); plate.Placement=App.Placement(origin,rot)
    for x,y in g['plate']['holes_mm']:
        p=transform(t,(x,y,zbase)); plate=plate.cut(Part.makeCylinder(g['plate']['hole_diameter_mm']/2,size[2],vector(p)))
    if not plate.isValid(): raise ValueError('invalid plate')
    po=feature(T+'_Top_Anchor_Plate',plate,tower,(0.85,0.65,0.2)); plate_objects.append(po); tower_solids[T].append(po)
    # Idealised rigid links make the physical offsets explicit for the FEM engineer.
    hub=transform(t,(0,0,zbase+size[2])); mark(T+'_Plate_Reference',hub,attach,'plate_reference')
    for i,p in enumerate(top_chords):
        name=T+'_Plate_Rigid_'+str(i+1); element(name,p,hub,'rigid_link','','plate','rigid'); feature('CL_'+name,line(p,hub),co)
        mark(T+'_Plate_Chord_'+str(i+1),p,attach,'plate_chord_connection')
    high=transform(t,g['highline_attachment_local_mm'][T]); mark(T+'_Highline_Attachment',high,attach,'highline_attachment')
    name=T+'_Highline_Offset'; element(name,hub,high,'rigid_link','','plate','rigid'); feature('CL_'+name,line(hub,high),co)
    linked_plate_points={tuple(round(c,6) for c in high)}
    for a in anchors:
        if a['tower']!=T: continue
        p=transform(t,a['attachment_local_mm']); mark(a['id']+'_Tower_Attachment',p,attach,'guy_attachment')
        key=tuple(round(c,6) for c in p)
        if key not in linked_plate_points:
            name=a['id']+'_Plate_Offset'; element(name,hub,p,'rigid_link','','plate','rigid'); feature('CL_'+name,line(hub,p),co)
            linked_plate_points.add(key)
guygroup=group('Guy_Lines'); guys={T:group('Guys_'+T,guygroup) for T in 'AB'}
for a in anchors:
    start=transform(g['tower_'+a['tower']],a['attachment_local_mm']); end=tuple(a['ground_mm']); mark(a['id']+'_Ground',end,points_group,'ground_anchor')
    material=a['material'] or 'unknown'; obj=feature('Guy_'+a['id'],line(start,end),guys[a['tower']],{'dyneema_guy':(0.15,0.5,0.9),'carbon_guy':(0.15,0.15,0.15),'polyester':(0.3,0.7,0.25)}.get(material,(0.6,0.4,0.6)))
    obj.addProperty('App::PropertyString','MaterialId'); obj.MaterialId=material
    obj.addProperty('App::PropertyString','NominalDiameter'); obj.NominalDiameter=str(a['diameter_mm']) if a['diameter_mm'] is not None else 'unknown'
    obj.addProperty('App::PropertyString','InitialPretension'); obj.InitialPretension=str(a['pretension_N']) if a['pretension_N'] is not None else 'unknown'
    obj.addProperty('App::PropertyString','UnstretchedLength'); obj.UnstretchedLength=str(a['unstretched_length_mm']) if a['unstretched_length_mm'] is not None else 'unknown'
    element('Guy_'+a['id'],start,end,'tension_only','',material,'cable',a['unstretched_length_mm'],a['pretension_N'],a['constitutive_model']); feature('CL_Guy_'+a['id'],line(start,end),centre_cables)
hg=group('Highline_Assembly'); aa=transform(g['tower_A'],g['highline_attachment_local_mm']['A']); bb=transform(g['tower_B'],g['highline_attachment_local_mm']['B']); delta=vector(bb)-vector(aa); length=g['bungee']['current_length_mm'];
if delta.Length <= 2*length: raise ValueError('Bungees overlap or leave no highline')
delta.normalize(); ba=tuple(vector(aa)+delta*length); eb=tuple(vector(bb)-delta*length)
paths=[('Bungee_A',aa,ba,'bungee',g['bungee']['unstretched_length_mm'],None),('Dyneema_Highline',ba,eb,'dyneema_highline',g['highline']['unstretched_length_mm'],g['highline']['pretension_N']),('Bungee_B',eb,bb,'bungee',g['bungee']['unstretched_length_mm'],None)]
for name,a,b,mat,rest,pret in paths:
    feature(name,line(a,b),hg,(1.0,0.3,0.05) if mat=='bungee' else (0.15,0.45,1.0)); element(name,a,b,'axial_spring' if mat=='bungee' else 'tension_only','',mat,'axial',rest,pret); feature('CL_'+name,line(a,b),centre_cables)
    if mat=='bungee':
        obj=doc.getObject(name); obj.addProperty('App::PropertyLength','MaximumLength'); obj.MaximumLength=g['bungee']['maximum_length_mm']
        obj.addProperty('App::PropertyLength','UnstretchedLength'); obj.UnstretchedLength=rest
        obj.addProperty('App::PropertyLength','GeometricLength'); obj.GeometricLength=math.dist(a,b)
if App.GuiUp: centres.ViewObject.Visibility=False
doc.recompute()
os.makedirs(os.path.join(ROOT,'models'),exist_ok=True); os.makedirs(os.path.join(ROOT,'exports'),exist_ok=True)
doc.saveAs(os.path.join(ROOT,'models','Highline_Permarig.FCStd'))
def step(filename,objects):
    Part.export(objects,os.path.join(ROOT,'exports',filename))
step('truss_assembly.step',solids)
for T in 'AB': step('tower_'+T+'.step',tower_solids[T])
for typ,length in [('H34V',3000),('H34V',4000),('X34V',5000)]:
    key=next(k for k in section_solids if k.startswith('A_'+typ+'_'+str(length)+'_')); step(typ+'_'+str(length)+'.step',section_solids[key])
step('top_plate.step',[plate_objects[0]])
step('structural_centrelines.step',centre_objects)
def csvout(name,headers,rows):
    with open(os.path.join(ROOT,'exports',name),'w',newline='') as f:
        w=csv.writer(f); w.writerow(headers); w.writerows(rows)
csvout('nodes.csv',['node_id','x_mm','y_mm','z_mm'],[[v,*k] for k,v in nodes.items()])
csvout('elements.csv',['element_id','start_node','end_node','element_type','cross_section_id','material_id','geometric_length_mm','unstretched_length_mm','initial_pretension_N','connection_type','constitutive_model','member_id'],elements)
csvout('cross_sections.csv',['section_id','outside_diameter_mm','inside_diameter_mm','wall_mm','area_mm2','Iy_mm4','Iz_mm4','J_mm4'],section_props.values())
csvout('attachment_support_points.csv',['id','type','x_mm','y_mm','z_mm'],point_rows)
with open(os.path.join(ROOT,'exports','centrelines.json'),'w') as f: json.dump({'units':'mm','nodes':{v:k for k,v in nodes.items()},'elements':elements},f)
print('GENERATED',len(solids),'tube solids,',len(nodes),'nodes,',len(elements),'elements')
