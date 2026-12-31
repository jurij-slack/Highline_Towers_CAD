"""Run under freecad_env after figures. Reopen and verify the physical-scale snapshots."""

import FreeCAD  # noqa: F401 - initialise the application before the GUI
import FreeCADGui

FreeCADGui.showMainWindow()
import json
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui
import Part
from pivy import coin  # noqa: F401 - initialise Coin before document teardown.

RUNS = Path(__file__).resolve().parents[1] / "results32/runs"


def tube(a, b, r):
    a, b = App.Vector(*a), App.Vector(*b)
    return Part.makeCylinder(r, (b - a).Length, a, b - a)


def build(key):
    data = json.loads((RUNS / (key + ".json")).read_text())
    doc = App.newDocument(key)
    doc.Label = f"{key}   {data['time_s']:.4f} s   1x   local mm"
    for i, (a, b) in enumerate(data["mm"]):
        obj = doc.addObject("Part::Feature", "Member")
        obj.Label = data["element"][i]
        obj.Shape = tube(a, b, data["radius_mm"][i])
        for k in ("vm_MPa", "amp_MPa"):
            obj.addProperty("App::PropertyFloat", k, "Section").__setattr__(k, data[k][i])
        # Blue to red, fixed range from zero to 60 MPa.
        u = min(1.0, obj.vm_MPa / 60)
        obj.ViewObject.ShapeColor = (
            0.12 + 0.84 * u,
            0.37 + 0.37 * (1 - abs(2 * u - 1)),
            0.86 - 0.75 * u,
        )
    for chain in data["guys_mm"]:
        guy = doc.addObject("Part::Feature", "Guy")
        guy.Shape = Part.makePolygon([App.Vector(*x) for x in chain])
        guy.ViewObject.LineColor = (0.30, 0.42, 0.49)
    doc.recompute()
    Gui.activeDocument().activeView().viewAxonometric()
    Gui.activeDocument().activeView().fitAll()
    target = RUNS / (key + ".FCStd")
    doc.saveAs(str(target))
    App.closeDocument(doc.Name)
    doc = App.openDocument(str(target))
    members = [o for o in doc.Objects if hasattr(o, "vm_MPa")]
    assert len(members) == len(data["mm"]) and all(o.Shape.isValid() for o in members)
    assert abs(max(o.vm_MPa for o in members) - max(data["vm_MPa"])) < 1e-5
    print(key, len(members), max(o.vm_MPa for o in members), flush=True)
    if key == "DA_standing":
        App.closeDocument(doc.Name)


for key in ("DA_standing", "DA_b300"):
    build(key)
