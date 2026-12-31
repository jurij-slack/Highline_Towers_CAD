"""Optional snapshots of the reopened FreeCADGui scene, using the Phase 2 EGL context."""
import ctypes as C
import time
import math
import re

import FreeCADGui as Gui
import numpy as np
from PIL import Image
from pivy import coin
from PySide6 import QtCore, QtWidgets

from site_coordinates import require
from site_views import context


def tree(folder):
    for widget in Gui.getMainWindow().findChildren(QtWidgets.QTreeWidget):
        if widget.metaObject().className() != "Gui::TreeWidget" or not widget.topLevelItemCount():
            continue
        QtCore.QMetaObject.invokeMethod(widget, "onUpdateStatus", QtCore.Qt.DirectConnection)
        widget.setStyleSheet("QTreeWidget { background: white; color: #172b36; font-size: 15px; }")
        widget.expandAll()
        root = widget.topLevelItem(0)
        require(root.childCount() >= 8, "FreeCAD tree incomplete")
        def collapse(item):
            for i in range(item.childCount()):
                child = item.child(i)
                if child.text(0).startswith(("Tower ", "References ", "Graph ", "Vegetation Areas", "Fences and Walls",
                                             "Roads and Paths","Sports Infrastructure", "Trees", "Buildings")):
                    child.setExpanded(False)
                else:
                    collapse(child)
        collapse(root)
        widget.setFixedSize(510, 1550)
        widget.setColumnWidth(0, 445)
        widget.doItemsLayout()
        require(widget.grab().save(str(folder/"tree.png")), "Unable to capture tree")
        return
    raise RuntimeError("No FreeCAD tree")


def plate_view(buffer, camera, tower, points, mode, path):
    """Render a Qt inspection view with leaders projected from the reopened CAD vertices."""
    from PySide6 import QtGui
    from PySide6.QtCore import QPointF, QRectF
    h, w, _ = buffer.shape
    image = QtGui.QImage(buffer.data, w, h, QtGui.QImage.Format_RGB888).copy()
    draw = QtGui.QPainter(image)
    draw.setRenderHint(QtGui.QPainter.Antialiasing)
    color, pen = QtGui.QColor, QtGui.QPen
    ink, muted = "#112f42", "#425d6b"

    def text(x, y, value, size, shade=ink, bold=False):
        font = QtGui.QFont("DejaVu Sans")
        font.setPixelSize(size)
        font.setBold(bold)
        draw.setFont(font)
        draw.setPen(color(shade))
        draw.drawText(x, y, value)

    def project(p):
        offset = coin.SbVec3f(*p) - camera.position.getValue()
        v = camera.orientation.getValue().inverse().multVec(offset)
        return w/2 + h*v[0]/camera.height.getValue(), h/2 - h*v[1]/camera.height.getValue()

    labels = []
    for marker in points:
        if not hasattr(marker, "AttachmentId") or marker.MechanicalAssociation != "Unresolved":
            continue
        x,y = project(marker.Shape.Vertexes[0].Point)
        lx,ly,lz = marker.LocalMm
        main = marker.AttachmentRole == "highline"
        shade = "#b01f56" if main else "#006b72"
        name = marker.Label.removeprefix(tower.TowerId+" ").split(" · ")[0]
        if abs(x-w/2) < 160 and abs(y-h/2) > 200:
            cx,cy = int(x), (185 if y<h/2 else h-185)
        else:
            cx,cy = (212 if x<w/2 else w-212), int(y)
        labels.append([cx,cy,x,y,name,shade,f"X {lx:g}    Y {ly:g}"])
    labels.sort(key=lambda row: row[1])
    last = {}
    for row in labels:
        cx = row[0]
        row[1] = max(row[1], last.get(cx,0)+116)
        last[cx] = row[1]
    for cx,cy,x,y,name,shade,xy in labels:
        for stroke, width in [("#ffffff",8),(shade,4)]:
            draw.setPen(pen(color(stroke),width))
            draw.drawLine(QPointF(x,y),QPointF(cx,cy))
        draw.setPen(pen(color("white"),5))
        draw.setBrush(color(shade))
        draw.drawEllipse(QPointF(x,y),15,15)
        draw.setPen(pen(color(shade),2))
        draw.setBrush(color("white"))
        draw.drawRoundedRect(QRectF(cx-164,cy-49,328,98),12,12)
        text(cx-140,cy-6,name,32,shade,True)
        text(cx-140,cy+30,xy,25,muted)
    draw.fillRect(0,0,w,110,color(ink))
    text(50,70,f"Tower {tower.TowerId}    /    {mode}",43,"white",True)
    text(w-590,68,"Tower-local coordinates   ·   mm",29,"#c6ebed")
    draw.fillRect(0,h-110,w,110,color("white"))
    text(52,h-64,"Guy points are schematic. Hole centres and mechanical connections are separate.",29,ink,True)
    text(52,h-23,"Local +X right, +Y up in plan    /    Plate top Z " + f"{tower.Group[-1].Shape.BoundBox.ZMax - tower.BaseMm.z:g} mm",26,muted)
    draw.end()
    require(image.save(str(path)), "Could not capture "+str(path))


def screenshots(doc, folder):
    tree(folder)
    w, h = 1800, 1440
    gl = context(w,h)
    root = coin.SoSeparator()
    camera = coin.SoOrthographicCamera()
    camera.viewportMapping = coin.SoCamera.LEAVE_ALONE
    camera.aspectRatio = w/h
    root.addChild(camera)
    for direction, intensity in [((.55,-.5,-.7),1.), ((-.2,.5,-.7),.45)]:
        light = coin.SoDirectionalLight()
        light.direction.setValue(*direction)
        light.intensity = intensity
        root.addChild(light)
    root.addChild(Gui.activeDocument().activeView().getSceneGraph())
    action = coin.SoGLRenderAction(coin.SbViewportRegion(w,h))
    gl.glEnable(0x0B71)
    gl.glClearColor(*map(C.c_float,[.92,.94,.95,1]))
    timings = {}

    def render(name, center, size, tilt=1.03, turn=1., overlay=None):
        start = time.perf_counter()
        vec = coin.SbVec3f
        rx = coin.SbRotation(vec(1,0,0), tilt)
        rz = coin.SbRotation(vec(0,0,1), turn)
        camera.orientation.setValue(rx*rz)
        direction = camera.orientation.getValue().multVec(vec(0,0,1))
        camera.position.setValue(vec(*center)+direction*(size*2))
        camera.height = size
        camera.nearDistance = size*.2
        camera.farDistance = size*4
        gl.glClear(0x4100)
        action.apply(root)
        buf = np.empty((h,w,3), np.uint8)
        gl.glReadPixels(0,0,w,h,0x1907,0x1401,C.c_void_p(buf.ctypes.data))
        require(buf.std()>8, "Unexpected blank scene "+name)
        path = folder/(name+".png")
        if overlay:
            plate_view(buf[::-1].copy(), camera, *overlay, path)
        else:
            Image.fromarray(buf[::-1]).save(path)
        timings[name] = time.perf_counter()-start

    if doc.getObject("Surroundings"):
        render("complete", (74000,72000,4500), 170000, .92, .48)
        if not doc.getObject("Towers"):
            render("top", (74000,72000,0), 158000, 0., 0.)
            render("axonometric", (74000,72000,4500), 168000, 1.03, .85)
            render("buildings", (100000,38500,4000), 92000, 1., -.54)
            doc.Buildings.Visibility = False
            render("vegetation", (53000,70000,5000), 104000, .93, .6)
            doc.Vegetation.Visibility = False
            doc.Roads_and_Paths.Visibility = True
            doc.Orthophoto_Visualization.Visibility = False
            render("infrastructure", (65000,74000,0), 142000, .6, .32)
            return dict(method="FreeCADGui / Coin / EGL offscreen", render_png_s=timings)
    towers = doc.Towers.Group
    positions = [list(t.BaseMm) for t in towers] + [list(a.ReferenceMm) for a in doc.Ground_Anchors.Group]
    if positions:
        bounds = np.array(positions)
        center = (bounds.min(axis=0)+bounds.max(axis=0))/2
        width = max(30000, np.linalg.norm(np.ptp(bounds,axis=0)))
    else:
        center, width = np.array(list(doc.DGM_Ground_Mesh.Mesh.BoundBox.Center)), 180000
    parcel = doc.Property_1824_Boundary.Shape.BoundBox
    top = np.array(list(parcel.Center))
    render("top", top, max(parcel.YLength, width, 2*np.max(abs(center-top))+width)*1.1, 0., 0.)
    render("axonometric", center+[0,0,5000], width*.89, 1.08, .83)
    if towers:
        tower = towers[0]
        base = np.array(list(tower.BaseMm))
        render("guys", base+[0,0,4500], 30000, 1.05, .9)
        render("tower", base+[0,0,6000], 14600, 1.38, .48)
        refs = {group.TowerId:group.Group for group in doc.Attachment_Points.Group}
        detailed = [t for t in towers if t.Representation != "marker"]
        doc.Attachment_Points.Visibility = True
        names = set()
        for i, t in enumerate(detailed):
            name = "plate_" + re.sub("[^A-Za-z0-9_-]", "_", t.TowerId)[:64]
            while name in names:
                name += "_"
            names.update((name, name+"_top", name+"_diagram"))
            plate = next(o for o in t.Group if o.Component == "Top_Plate")
            centre = np.array(list(plate.Shape.BoundBox.Center))
            yaw = math.radians(t.YawDeg)
            render(name, centre-[0,0,70], 690, .78, yaw-.29, (t,refs[t.TowerId],"Plate detail"))
            if i == 0:
                (folder/"plate.png").write_bytes((folder/(name+".png")).read_bytes())
            render(name+"_top", centre, 590, 0., yaw, (t,refs[t.TowerId],"Top view"))
            doc.Guy_Lines.Visibility = doc.Highlines.Visibility = False
            render(name+"_diagram", centre, 590, 0., yaw, (t,refs[t.TowerId],"Attachment diagram"))
            doc.Guy_Lines.Visibility = doc.Highlines.Visibility = True
        if tower.Representation != "marker":
            if doc.getObject("Surroundings"):
                doc.Surroundings.Visibility = False
            doc.Installation.Visibility = False
            for group in (doc.Cadastre, doc.Imagery, doc.Terrain):
                group.Visibility = False
            feet = [o for o in tower.Group if o.Component == "Bottom_Plate"]
            if feet:
                doc.Installation.Visibility = True
                doc.Attachment_Points.Visibility = False
                if doc.getObject("Bowlines"):
                    for t in detailed:
                        render("loops_"+t.TowerId, np.array(list(t.BaseMm))+[0,0,7140],
                               620, 1.18, math.radians(t.YawDeg)-.51)
                    doc.Guy_Lines.Visibility = False
                    for loop in doc.Bowlines.Group:
                        if loop.TowerId == tower.TowerId:
                            x,y,_ = np.array(list(loop.Shape.CenterOfMass))-base
                            render(loop.Name, list(loop.Shape.CenterOfMass), 222, 1.14,
                                   math.atan2(y,x)+math.pi/2+.79)
                    doc.Guy_Lines.Visibility = True
                render("recess", base+[0,0,110], 630, 1.22, .58)
                if doc.getObject("Excavations"):
                    doc.Excavations.Visibility = False
                for obj in tower.Group:
                    obj.Visibility = obj in feet
                render("bottom_plate", base+[0,0,15], 405, .8, .57)
                doc.Installation.Visibility = False
            if doc.getObject("Foundation_Sections"):
                doc.Foundation_Sections.Visibility = True
                render("section", base+[0,0,165], 510, math.pi/2, math.radians(tower.YawDeg))
                doc.Foundation_Sections.Visibility = False
            doc.Structural_Reference.Visibility = True
            render("structure", base+[0,0,6000], 14200, 1.42, .5)
            render("interface", base+[0,0,7000], 2250, 1.25, .5)
    return dict(method="FreeCADGui / Coin / EGL offscreen", render_png_s=timings)
