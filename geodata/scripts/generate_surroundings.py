"""Native batch stage. Use generate_surroundings.sh to stage and publish the files."""
import FreeCAD
import FreeCADGui
FreeCADGui.showMainWindow()

import shutil
import sys
import time
import uuid
from pathlib import Path
import FreeCAD as App
import FreeCADGui as Gui
import Mesh
from pivy import coin
from site_coordinates import ROOT, CAD, read, require, write
from surroundings_cad import populate, validate_context
sys.path.insert(0,str(ROOT.parent/"installations/scripts"))
from validate_cad_installation import tree_signature, site_signature


def generate(folder,stage,enhanced,data):
    name = "Property_1824_with_surroundings" if enhanced else "Surroundings_1824"
    start = time.perf_counter()
    path = stage/(name+".FCStd")
    require(not path.exists() and stage.resolve()!=CAD.parent,"Expected fresh stage")
    if enhanced:
        copy = stage/"input.FCStd"
        shutil.copyfile(CAD,copy)
        doc = App.openDocument(str(copy))
        original = str(doc.Uid)
        doc.Uid = str(uuid.uuid4())
        site = site_signature(doc)
    else:
        doc = App.newDocument(name)
    doc.Label = name
    populate(doc,data)
    view = Gui.activeDocument().activeView()
    view.setAnimationEnabled(False)
    view.viewAxonometric()
    view.fitAll()
    tree = tree_signature(doc)
    doc.saveAs(str(path))
    App.closeDocument(doc.Name)
    saved = time.perf_counter()
    doc = App.openDocument(str(path))
    doc.recompute()
    opened = time.perf_counter()
    after = tree_signature(doc)
    require(after==tree,"Tree or styles changed "+str([k for k in tree if tree[k]!=after.get(k)][:5]))
    report = dict(file=path.name,bytes=path.stat().st_size,objects=len(doc.Objects),
                  generation_s=saved-start,reopen_s=opened-saved,uid=str(doc.Uid),reopened=True)
    if enhanced:
        require(str(doc.Uid)!=original and not doc.Installation.Group and site_signature(doc)==site,"Property changed")
        report.update(site=site,source_uid=original)
    report["context"]=validate_context(doc,data,True)
    report["validation_s"]=time.perf_counter()-opened
    print(name,report["objects"],"objects verified")
    if enhanced:
        from installation_views import screenshots
        report["views"]=screenshots(doc,folder/"diagnostics")
    else:
        App.closeDocument(doc.Name)
    return report


if __name__=="__main__":
    folder,stage = map(Path,sys.argv[1:])
    data = read(folder/"resolved_surroundings.json")
    (folder/"diagnostics").mkdir(exist_ok=True)
    reports = [generate(folder,stage,mode,data) for mode in (False,True)]
    require(len({reports[1]["source_uid"],*(r["uid"] for r in reports)})==3,"Repeated UUID")
    write(folder/"validation_results.json",dict(freecad=App.Version()[:3],documents=reports,
          unresolved=data["unresolved"],counts=data["counts"]))
