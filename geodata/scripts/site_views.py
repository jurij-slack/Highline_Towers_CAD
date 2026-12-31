"""Capture the reopened FreeCADGui scene with Coin and a surfaceless Mesa context."""
import ctypes as C
import time
import numpy as np
from PIL import Image
from pivy import coin
import FreeCADGui as Gui
from PySide6 import QtWidgets
from site_coordinates import OUT, require

DEST = OUT/"diagnostics"


def context(w, h):
    # The Qt offscreen plugin cannot create a QOpenGLWidget here. Bind the
    # desktop OpenGL API to a Mesa pbuffer for Coin's render action instead.
    ptr, integer = C.c_void_p, C.c_int
    egl = C.CDLL("libEGL.so.1")

    def function(name, result, *args):
        f = getattr(egl, "egl"+name)
        f.restype = result
        f.argtypes = args
        return f

    def attributes(*values):
        return (integer*(len(values)+1))(*values, 0x3038)  # EGL_NONE

    display = function("GetPlatformDisplay",ptr,integer,ptr,ptr)(0x31DD,None,None)
    initialize = function("Initialize",integer,ptr,ptr,ptr)
    require(display and initialize(display,None,None), "Cannot initialize EGL surfaceless display")
    require(function("BindAPI",integer,integer)(0x30A2), "EGL desktop OpenGL unavailable")
    config, count = ptr(), integer()
    # EGL_PBUFFER_BIT, EGL_OPENGL_BIT, 24-bit depth, 8-bit RGB channels.
    params = attributes(0x3033,1, 0x3040,8, 0x3025,24, 0x3024,8, 0x3023,8, 0x3022,8)
    choose = function("ChooseConfig",integer,ptr,ptr,ptr,integer,ptr)
    require(choose(display,params,C.byref(config),1,C.byref(count)) and count.value,
            "No matching EGL pbuffer configuration")
    surface = function("CreatePbufferSurface",ptr,ptr,ptr,ptr)(
        display,config,attributes(0x3057,w,0x3056,h))
    ctx = function("CreateContext",ptr,ptr,ptr,ptr,ptr)(display,config,None,attributes())
    current = function("MakeCurrent",integer,ptr,ptr,ptr,ptr)
    require(surface and ctx and current(display,surface,surface,ctx), "EGL binding failed")
    gl = C.CDLL("libGL.so.1")
    gl.glGetString.restype = C.c_char_p
    print("Rendering via", gl.glGetString(0x1F02).decode())
    return gl


def tree():
    from PySide6 import QtCore
    for widget in Gui.getMainWindow().findChildren(QtWidgets.QTreeWidget):
        if widget.metaObject().className()=="Gui::TreeWidget" and widget.topLevelItemCount():
            QtCore.QMetaObject.invokeMethod(widget, "onUpdateStatus", QtCore.Qt.DirectConnection)
            widget.setStyleSheet("QTreeWidget { background: white; color: #172b36; font-size: 15px; }")
            widget.expandAll()
            require(widget.topLevelItem(0).childCount()==7, "Document tree did not populate")
            widget.setFixedSize(460,530)
            widget.setColumnWidth(0,395)
            widget.doItemsLayout()
            require(widget.grab().save(str(DEST/"tree.png")), "Unable to capture tree")
            return
    raise RuntimeError("No document tree")


def capture(doc,meta):
    tree()
    w,h = 1600,1800
    gl = context(w,h)
    view = Gui.activeDocument().activeView()
    root = coin.SoSeparator()
    cam = coin.SoOrthographicCamera()
    root.addChild(cam)
    light = coin.SoDirectionalLight()
    light.direction.setValue(0.55,-0.5,-0.7)
    root.addChild(light)
    fill = coin.SoDirectionalLight()
    fill.direction.setValue(-0.2,0.5,-0.7)
    fill.intensity = 0.35
    root.addChild(fill)
    root.addChild(view.getSceneGraph())
    action = coin.SoGLRenderAction(coin.SbViewportRegion(w,h))
    bbox = doc.DGM_Ground_Mesh.Mesh.BoundBox
    x,y,z = list(bbox.Center)
    size = max(bbox.XLength,bbox.YLength)
    cam.position.setValue(x,y,z+size*2)
    cam.nearDistance = size
    cam.farDistance = size*3
    cam.height = max(bbox.XLength*h/w,bbox.YLength)*1.07
    cam.viewportMapping = coin.SoCamera.LEAVE_ALONE
    cam.aspectRatio = w/h
    gl.glEnable(0x0B71)
    gl.glClearColor(*map(C.c_float,[.92,.94,.95,1]))

    def render(name):
        start = time.perf_counter()
        gl.glClear(0x4100)
        action.apply(root)
        buf = np.empty((h,w,3),np.uint8)
        gl.glReadPixels(0,0,w,h,0x1907,0x1401,C.c_void_p(buf.ctypes.data))
        image = buf[::-1]
        Image.fromarray(image).save(DEST/(name+".png"))
        print(name,time.perf_counter()-start)
        return image

    for o in doc.Objects:
        if o.TypeId in ("Mesh::Feature","Part::Feature","App::InventorObject"):
            o.Visibility = o.Name in ("DGM_Ground_Mesh","Orthophoto_Visualization",
                                      "Property_1824_Boundary","Boundary_Highlight")
    start = time.perf_counter()
    top = render("top")
    duration = time.perf_counter()-start
    # Compare independently predicted texture pixels at native image centres.
    photo = meta["photo"]
    gt = photo["transform"]
    e0,n0,_ = meta["terrain"]["origin_m"]
    xx = ((gt[0]-e0 + (np.arange(photo["width"])+.5)*gt[1])*1000-x)
    yy = ((gt[3]-n0 + (np.arange(photo["height"])+.5)*gt[5])*1000-y)
    scale = h/cam.height.getValue()
    i,j = (h/2-yy*scale).astype(int),(w/2+xx*scale).astype(int)
    reference = np.asarray(Image.open(OUT/"orthophoto.png")).astype(float)
    sample = top[i[:,None],j]
    mae = float(np.mean(np.abs(sample-reference)))
    flipped = min(float(np.mean(np.abs(sample-ref))) for ref in
                  (reference[::-1],reference[:,::-1],reference[::-1,::-1]))
    require(mae < .5*flipped, "Ambiguous photo orientation")
    print("Top view RGB mean absolute error",mae)
    cam.orientation.setValue(coin.SbRotation(coin.SbVec3f(1,0,0),1.02) *
                             coin.SbRotation(coin.SbVec3f(0,0,1),.62))
    direction = cam.orientation.getValue().multVec(coin.SbVec3f(0,0,1))
    cam.position.setValue(coin.SbVec3f(x,y,z)+direction*(size*2))
    cam.height = max(size*1.35,cam.height.getValue())
    render("axonometric")
    doc.Orthophoto_Visualization.Visibility = False
    doc.DGM_Ground_Mesh.ViewObject.DisplayMode = "Flat Lines"
    doc.DGM_Ground_Mesh.ViewObject.LineColor = (.36,.49,.42)
    render("ground")
    doc.DGM_Ground_Mesh.Visibility = False
    doc.Property_1824_Boundary.Visibility = False
    doc.Boundary_Highlight.Visibility = False
    doc.DOM_Surface_Mesh.Visibility = True
    render("surface")
    require(mae < 14,"Texture alignment failed")
    return dict(view="FreeCADGui Coin scene / EGL",top_mae=mae,
                best_mirrored_mae=flipped,top_render_and_save_s=duration)
