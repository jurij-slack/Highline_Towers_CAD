"""Extra native fixtures in a temporary FCStd, including explicit nondefault decisions."""
import FreeCAD
import FreeCADGui
FreeCADGui.showMainWindow()

import FreeCAD as App
import FreeCADGui as Gui
import Mesh
from pathlib import Path
import tempfile
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from pivy import coin
from PySide6 import QtCore
from surroundings_cad import populate, validate_context
from site_coordinates import read, ROOT, require


def check_copy(path):
    Gui.updateGui()
    doc = App.openDocument(str(path))
    doc.recompute()
    require(len(App.listDocuments())==1 and all("Invalid" not in o.State for o in doc.Objects),
            "Invalid or dependent document")
    validate_context(doc,read(ROOT/"processed/phase4/resolved_surroundings.json"))
    App.closeDocument(doc.Name)
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)


def test():
    data = read(ROOT/"processed/phase4/resolved_surroundings.json")
    building = dict(next(r for r in data["objects"] if r["id"]=="geb_71"))
    building.update(roof_type="gabled",ridge_deg=35.,height_m=10.,eaves_height_m=7.,visible=False)
    fence = dict(next(r for r in data["objects"] if r["id"]=="lin_1729"))
    fence.pop("display_height_m")
    fence.update(height_m=1.,thickness_m=.05,paths_mm=[fence["paths_mm"][0][:4]])
    tree = dict(next(r for r in data["objects"] if r["id"]=="symbpkt1_39"))
    tree.update(height_m=10.,diameter_m=3.)
    data["objects"]=[building,tree,fence]
    doc = App.newDocument()
    populate(doc,data)
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder)/"fixture.FCStd")
        doc.saveAs(path)
        App.closeDocument(doc.Name)
        QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.DeferredDelete)
        doc = App.openDocument(path)
        doc.recompute()
        validate_context(doc,data,True)
        require(not doc.Context_geb_71.Visibility and len(doc.Context_lin_1729.Shape.Solids)==3,
                "Lost manual changes")


if len(sys.argv)>1:
    check_copy(Path(sys.argv[1]))
else:
    test()
