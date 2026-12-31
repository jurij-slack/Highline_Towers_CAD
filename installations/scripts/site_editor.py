#!/usr/bin/python3
"""Edit one installation against the read-only Phase 2 property."""
import argparse
import os
from pathlib import Path
import sys

from PyQt5 import QtWidgets as q
from PyQt5.QtCore import Qt, QProcess, QUrl, QPointF, QRectF
from PyQt5.QtGui import QDesktopServices, QColor, QPainter, QPen, QPixmap
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib import patheffects as pe
from matplotlib.patches import Polygon
from matplotlib.collections import LineCollection
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar
import numpy as np

from installation_config import (CONFIGS, EXISTING, GROUPS, POINTS, SOURCES, STATUSES,
                                 Installation, new_config, new_point, require)
from installation_geometry import rotate, site

LABELS = dict(zip(GROUPS, ("Tower", "Anchor", "Highline", "Guy line")))
COLORS = dict(zip(GROUPS, ("#28e5ff", "#ffae44", "#35f1bb", "#ffdfb3")))
UNRESOLVED = "#fca5ed"
SELECTED = "#ff477f"
INK = "#142e38"
ERRORS = (ValueError, OSError, OverflowError)
HALO = [pe.withStroke(linewidth=3, foreground=INK)]


def combo(values, current=None):
    box = q.QComboBox()
    box.addItems(values)
    if current is not None:
        box.setCurrentText(current)
    return box


def numeric(text):
    return float(text) if text else None


class Form(q.QDialog):
    """Edit a copy. Invalid entries stay in the dialog until corrected or cancelled."""
    def __init__(self, parent, title):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.layout = q.QFormLayout(self)
        self.setMinimumWidth(435)
        self.fields = {}

    def add(self, key, label, value):
        widget = value if isinstance(value, q.QWidget) else q.QLineEdit("" if value is None else str(value))
        self.fields[key] = widget
        self.layout.addRow(label, widget)
        return widget

    def value(self, key):
        widget = self.fields[key]
        if isinstance(widget, q.QComboBox):
            return widget.currentText()
        if isinstance(widget, q.QPlainTextEdit):
            return widget.toPlainText()
        return widget.text().strip()

    def submit(self, build):
        buttons = q.QDialogButtonBox(q.QDialogButtonBox.Ok | q.QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        self.layout.addRow(buttons)
        while self.exec_():
            try:
                return build()
            except ERRORS as exc:
                q.QMessageBox.warning(self, "Check entries", str(exc))

    def text_area(self, key, label, text):
        field = self.add(key, label, q.QPlainTextEdit(text))
        field.setFixedHeight(58)


def edit_point(window, group, item, old):
    plan = window.plan
    form = Form(window, "Edit location" if old else "Add location")
    form.add("id", "Identifier", item["id"])
    if group == "towers":
        types = combo(plan.types, item["tower_type"])
        form.add("tower_type", "Tower type", types)
        layouts = form.add("attachment_layout", "Plate layout", q.QComboBox())
        hint = q.QLabel()
        form.layout.addRow("", hint)

        def describe(key):
            spec = plan.types[key]
            hint.setText(f"{spec['name']}  ·  {spec['geometry_status']}")
            layouts.clear()
            layouts.addItem("Default", None)
            for name, entry in spec.get("attachment_layouts", {}).items():
                layouts.addItem(entry["name"], name)
            layouts.setEnabled(layouts.count() > 1)
            if key == item["tower_type"] and item.get("attachment_layout"):
                layouts.setCurrentIndex(layouts.findData(item["attachment_layout"]))
        types.currentTextChanged.connect(describe)
        describe(types.currentText())
        form.add("rotation_deg", "CAD rotation (° CCW)", item["rotation_deg"])
    form.layout.addRow(q.QLabel("Leave both coordinates blank to place on the map."))
    for axis in ("x_mm", "y_mm"):
        form.add(axis, "Local " + axis[0].upper() + " (mm)", item["position"][axis])
    mode = form.add("mode", "Elevation", combo(["terrain", "manual"], item["elevation_mode"]))
    manual = form.add("manual", "Manual local Z (mm)", item.get("manual_z_mm"))
    offset = form.add("offset", "DGM offset (mm)", item["elevation_offset_mm"])

    def switch(value):
        manual.setEnabled(value == "manual")
        offset.setEnabled(value == "terrain")
    mode.currentTextChanged.connect(switch)
    switch(mode.currentText())
    source = form.add("source", "Position source", combo(SOURCES, item["position_source"]))
    unc = form.add("unc", "Uncertainty (mm)", item.get("position_uncertainty_mm"))

    def coordinates_changed():
        source.setCurrentText("user_defined" if form.value("x_mm") or form.value("y_mm") else "unassigned")
        unc.clear()
    for axis in ("x_mm", "y_mm"):
        form.fields[axis].textEdited.connect(coordinates_changed)
    form.text_area("notes", "Notes", item.get("notes", ""))

    def build():
        record = dict(item, id=form.value("id"), notes=form.value("notes"),
                      position=dict(item["position"], x_mm=numeric(form.value("x_mm")),
                                    y_mm=numeric(form.value("y_mm"))),
                      elevation_mode=form.value("mode"), manual_z_mm=numeric(form.value("manual")),
                      elevation_offset_mm=numeric(form.value("offset")), position_source=form.value("source"),
                      position_uncertainty_mm=numeric(form.value("unc")))
        if group == "towers":
            record.update(tower_type=form.value("tower_type"), rotation_deg=numeric(form.value("rotation_deg")))
            if layouts.currentData():
                record["attachment_layout"] = layouts.currentData()
            else:
                record.pop("attachment_layout", None)
        return plan.edit(group, record, old), record["id"]
    return form.submit(build)


def plate_preview(widget, plan, uid, selected):
    """Unrotated local plan for inspecting a tower or choosing a guy endpoint."""
    spec = plan.types[plan.objects[uid]["tower_type"]] if uid else {}
    size = spec.get("plate_size_mm")
    widget.setVisible(bool(size))
    if not size:
        return
    image = QPixmap(150, 166)
    image.fill(QColor("#f4f7f8"))
    painter = QPainter(image)
    painter.setRenderHint(QPainter.Antialiasing)
    scale = 116 / max(size[:2])
    w, h = size[0]*scale, size[1]*scale
    painter.setPen(QPen(QColor("#456171"), 1.5))
    painter.setBrush(QColor("#dce6eb"))
    painter.drawRect(QRectF(75-w/2, 75-h/2, w, h))
    painter.drawText(image.rect().adjusted(0,0,0,-15), Qt.AlignCenter, "+Y ↑\n+X →")
    painter.drawText(0, 141, 150, 22, Qt.AlignCenter, "Plate " + uid)
    for key, point in plan.attachment_specs[uid].items():
        if point.get("xyz_mm") is None:
            continue
        x,y,_ = point["xyz_mm"]
        active = key == selected
        color = "#ba3161" if point.get("role") == "highline" else "#006b72"
        painter.setBrush(QColor("#ffac21" if active else color))
        painter.setPen(QPen(QColor(INK if active else "white"), 1.5))
        radius = 5.2 if active else 3.2
        painter.drawEllipse(QPointF(75+x*scale,75-y*scale), radius, radius)
    painter.end()
    widget.setPixmap(image)
    widget.setToolTip("Tower-local top view. Gold selected, teal guy, pink highline.")


def edit_line(window, group, item, old):
    plan = window.plan
    span = group == "highlines"
    towers = list(plan.attachments)
    anchors = [a["id"] for a in plan.data["ground_anchors"]]
    require(len(towers) >= (2 if span else 1) and (span or anchors),
            "Add two towers first" if span else "Add a tower and anchor first")
    form = Form(window, LABELS[group])
    form.add("id", "Identifier", item.get("id", ""))

    def endpoint(label, ref, default):
        tower = form.add(label, label + " tower", combo(towers, ref.get("tower_id", default)))
        attachment = form.add(label+"point", "Attachment", q.QComboBox())

        def populate(uid):
            attachment.clear()
            attachment.addItem("Unresolved", None)
            for name, point in plan.attachment_specs[uid].items():
                attachment.addItem(f"{point.get('label', name)}  ·  {point['status']}", name)
        tower.currentTextChanged.connect(populate)
        populate(tower.currentText())
        name = ref.get("attachment_id")
        if name:
            if attachment.findData(name) == -1:
                attachment.addItem(name + "  ·  missing", name)
            attachment.setCurrentIndex(attachment.findData(name))
        if not span:
            preview, warning = q.QLabel(), q.QLabel()
            form.layout.addRow("", preview)
            form.layout.addRow("", warning)
            def show_point():
                uid, key = tower.currentText(), attachment.currentData()
                plate_preview(preview, plan, uid, key)
                point = plan.attachment_specs[uid].get(key, {})
                warning.setText("⚠ Highline-only point selected for a guy."
                                if point.get("role") == "highline" else "")
            attachment.currentIndexChanged.connect(show_point)
            show_point()
        return lambda: dict(ref, tower_id=tower.currentText(), attachment_id=attachment.currentData())

    if span:
        start = endpoint("Start", item.get("start", {}), towers[0])
        end = endpoint("End", item.get("end", {}), towers[1])
        form.add("webbing", "Installed webbing (mm)", item.get("installed_webbing_mm"))
    else:
        start = endpoint("From", item, towers[0])
        form.add("anchor", "Ground anchor", combo(anchors, item.get("anchor_id")))
    form.add("status", "Connection status", combo(STATUSES, item.get("status", "planning")))
    form.text_area("description", "Description", item.get("description", ""))

    def build():
        if span:
            record = dict(item, start=start(), end=end(), installed_webbing_mm=numeric(form.value("webbing")))
        else:
            record = dict(start(), anchor_id=form.value("anchor"))
        record.update(id=form.value("id"), status=form.value("status"), description=form.value("description"))
        return plan.edit(group, record, old), record["id"]
    return form.submit(build)


def metres(value):
    return "unavailable" if value is None else f"{value/1000:.3f} m"


def degrees(value):
    return "unavailable" if value is None else f"{value:.2f}°"


def details(plan, uid):
    item, group = plan.objects[uid], plan.kinds[uid]
    rows = []
    if group in POINTS:
        base = plan.positions[uid]
        x, y, z = base or (None, None, item.get("manual_z_mm") if item["elevation_mode"] == "manual" else None)
        if group == "towers":
            spec = plan.types[item["tower_type"]]
            rows += [f"{spec['name']}  ·  {spec['geometry_status']}",
                     f"Height {metres(spec.get('height_mm'))}    CAD yaw {degrees(item['rotation_deg'])}"]
        rows += [f"X {metres(x)}    Y {metres(y)}    Z {metres(z)}"]
        if base:
            e, n, _ = site.to_geographic((x, y, 0))
            rows += [f"E {e:.3f} m    N {n:.3f} m"]
        else:
            rows += ["E, N unavailable"]
        rows += [f"DGM Z {metres(plan.ground[uid])}    {item['elevation_mode']}",
                 "DGM offset " + metres(item["elevation_offset_mm"])
                 + (" (inactive)" if item["elevation_mode"] == "manual" else ""),
                 item["position_source"] + "    uncertainty " + metres(item.get("position_uncertainty_mm")),
                 item.get("notes", "")]
    else:
        geo = plan.lines[uid]
        def ref(p):
            tower, key = p["tower_id"], p.get("attachment_id")
            point = plan.attachment_specs[tower].get(key, {})
            return f"{tower} / {point.get('label', key or 'unresolved')}"
        if group == "highlines":
            bases = geo["bases"]
            rows += [ref(item["start"]) + "  →  " + ref(item["end"]),
                     "Bases, horizontal  " + metres(bases["horizontal_mm"]),
                     "Bases, 3D  " + metres(bases["straight_mm"])]
            if item.get("nominal_base_mm"):
                rows += [f"Δ from {metres(item['nominal_base_mm'])} nominal  {metres(geo['base_delta_mm'])}"]
            rows += ["Grid azimuth, bases  " + degrees(bases["azimuth_deg"]),
                     "Installed webbing  " + metres(geo["installed_webbing_mm"])]
        else:
            rows += [ref(item) + "  →  " + item["anchor_id"],
                     "Inclination to anchor  " + degrees(geo["inclination_deg"])]
        rows += ["Endpoints, horizontal  " + metres(geo["horizontal_mm"]),
                 "Endpoints, straight 3D  " + metres(geo["straight_mm"]),
                 "Endpoint ΔZ  " + metres(geo["dz_mm"]),
                 "Grid azimuth, endpoints  " + degrees(geo["azimuth_deg"]),
                 "Attachments  " + " / ".join(geo["attachment_status"]),
                 "Connection  " + item.get("status", "planning"), item.get("description", "")]
    rows.extend(f"{level.upper()}  {text}" for level, key, text in plan.issues if key == uid)
    return "\n".join(filter(None, rows))


class Map(FigureCanvasQTAgg):
    def __init__(self, prop):
        fig = Figure(figsize=(6, 7), facecolor="#f4f7f8")
        super().__init__(fig)
        self.setMinimumSize(320, 350)
        self.ax = ax = fig.add_subplot()
        fig.subplots_adjust(left=.115, right=.97, bottom=.105, top=.97)
        photo, extent = prop.photo()
        ax.imshow(photo, extent=extent, origin="upper", interpolation="nearest", aspect="equal")
        ax.set(xlabel="X   East (m)", ylabel="Y   North (m)", autoscale_on=False)
        ax.tick_params(labelsize=9)
        self.neighbours = ax.add_collection(LineCollection(
            [np.array(n["xyz_mm"])[:, :2]/1000 for n in prop.boundaries["neighbours"]],
            colors="white", alpha=.7, linewidths=.9, visible=False))
        ax.plot(*(prop.ring/1000).T, color="#ffdb42", lw=1.8, path_effects=HALO)
        ax.annotate("N", xy=(.93, .97), xytext=(.93, .89), xycoords="axes fraction",
                    color="white", weight="bold", ha="center", zorder=10, path_effects=HALO,
                    arrowprops=dict(arrowstyle="-|>", color="white", lw=2))
        fig.text(.53, .013, "Land Tirol   /   © BEV    •    CC BY 4.0    •    EPSG:31254",
                 ha="center", fontsize=8, color=INK)
        self.bar = None
        ax.callbacks.connect("xlim_changed", self.scale)
        self.scale(ax)
        self.artists = []
        self.hits = []

    def scale(self, ax):
        if self.bar:
            self.bar.remove()
        run = abs(np.diff(ax.get_xlim())[0]) * .18
        unit = 10. ** np.floor(np.log10(run))
        size = unit * (5 if run >= 5*unit else 2 if run >= 2*unit else 1)
        self.bar = AnchoredSizeBar(ax.transData, size, f"{size:g} m", "lower left",
                                   pad=.35, borderpad=.7, color=INK)
        self.bar.patch.set_alpha(.9)
        ax.add_artist(self.bar)

    def draw_plan(self, plan, selected, visible):
        for artist in self.artists:
            artist.remove()
        self.artists.clear()
        self.hits.clear()
        ax = self.ax
        self.neighbours.set_visible(visible["neighbours"])
        for uid, geo in plan.lines.items():
            kind = plan.kinds[uid]
            if not visible[kind]:
                continue
            item = plan.objects[uid]
            a, b = geo["start_mm"], geo["end_mm"]
            unresolved = geo["straight_mm"] is None or item.get("status") == "unresolved"
            if kind == "highlines":
                a, b = a or geo["bases"]["start_mm"], b or geo["bases"]["end_mm"]
            else:
                a = a or plan.positions[item["tower_id"]]
            if a is None or b is None:
                continue
            xy = np.array([a[:2], b[:2]])/1000
            color = UNRESOLVED if unresolved else COLORS[kind]
            active = uid == selected
            line, = ax.plot(*xy.T, color=SELECTED if active else color,
                            lw=3 if active else (2.2 if kind == "highlines" else 1.4),
                            ls="--" if unresolved else "-", picker=5, path_effects=HALO,
                            zorder=4 if active else 3)
            self.artists.append(line)
            self.hits.append((uid, line))
        for uid, base in plan.positions.items():
            if base is None:
                continue
            x, y = np.array(base[:2])/1000
            kind, item = plan.kinds[uid], plan.objects[uid]
            tower = kind == "towers"
            color = SELECTED if uid == selected else COLORS[kind]
            if tower:
                size = plan.types[item["tower_type"]].get("footprint_mm")
                rotation = item["rotation_deg"]
                if size:
                    w, h = np.array(size)/2000
                    corners = [(x+dx, y+dy) for dx, dy in
                               (rotate(i*w, j*h, rotation) for i, j in ((1,1),(1,-1),(-1,-1),(-1,1)))]
                    self.artists.append(ax.add_patch(Polygon(corners, ec=color, fc="none", lw=2, zorder=6)))
                self.artists.append(ax.annotate("", (x,y), xytext=rotate(21, 0, rotation),
                    textcoords="offset points", arrowprops=dict(arrowstyle="<|-", lw=2, color=color),
                    zorder=7))
            marker, = ax.plot(x, y, marker="s" if tower else "o", ms=8 if tower else 6,
                              color=color, mec=INK, mew=1.2, zorder=8, picker=6)
            self.hits.append((uid, marker))
            # Keep the label away from the tip of the tower's local +X arrow.
            left = tower and -15 < (rotation+180) % 360-180 < 105
            self.artists.extend([marker, ax.annotate(uid, (x,y), (-7 if left else 7,6),
                                textcoords="offset points", ha="right" if left else "left",
                                weight="bold", color=color, fontsize=9, path_effects=HALO, zorder=9)])
        self.draw_idle()


def comparison(current, other):
    """Match objects by collection and ID, independent of their order in each file."""
    def describe(plan, uid, kind):
        if plan.kinds.get(uid) != kind:
            return "absent"
        item = plan.objects[uid]
        if kind in POINTS:
            base = plan.positions[uid]
            pos = ", ".join(map(metres, base)) if base else "unassigned"
            if kind == "towers":
                pos += f"  ·  {item['tower_type']}  {degrees(item['rotation_deg'])}"
            return pos
        def ref(p):
            return p["tower_id"] + "/" + (p.get("attachment_id") or "?")
        ends = ((ref(item["start"]), ref(item["end"])) if kind == "highlines"
                else (ref(item), item["anchor_id"]))
        return " → ".join(ends) + "  ·  " + metres(plan.lines[uid]["straight_mm"])
    rows = []
    for kind in GROUPS:
        names = dict.fromkeys(i["id"] for plan in (current, other) for i in plan.data[kind])
        for uid in names:
            rows.append([LABELS[kind]+" "+uid, describe(current, uid, kind), describe(other, uid, kind)])
    return rows


class MapToolbar(NavigationToolbar2QT):
    # Keep the normal navigation tools. Figure editing can change the map frame,
    # and Matplotlib's Save button would export pixels instead of saving the plan.
    toolitems = tuple(t for t in NavigationToolbar2QT.toolitems
                      if t[3] in ("home", "back", "forward", "pan", "zoom"))


class Editor(q.QMainWindow):
    def __init__(self, path=EXISTING):
        super().__init__()
        self.plan = Installation.load(path)
        self.path = Path(path).resolve()
        self.dirty = False
        self.placing = None
        self.resize(1050, 850)
        widget = q.QWidget()
        self.setCentralWidget(widget)
        layout = q.QHBoxLayout(widget)
        left, right = q.QVBoxLayout(), q.QVBoxLayout()
        layout.addLayout(left, 3)
        layout.addLayout(right, 2)
        self.map = Map(self.plan.property)
        self.nav = MapToolbar(self.map, self)
        left.addWidget(self.nav)
        left.addWidget(self.map, 1)
        self.map.mpl_connect("button_press_event", self.click)
        layers = q.QHBoxLayout()
        self.layers = {}
        for key, name in [("neighbours", "Neighbours"), ("highlines", "Highlines"), ("guy_lines", "Guys")]:
            box = q.QCheckBox(name)
            box.setChecked(key != "neighbours")
            box.toggled.connect(self.redraw)
            self.layers[key] = box
            layers.addWidget(box)
        layers.addWidget(q.QLabel("– –  Unresolved"))
        left.addLayout(layers)

        self.title = q.QLabel()
        self.title.setTextFormat(Qt.PlainText)
        self.title.setStyleSheet("font-weight: bold; font-size: 17px; color: #155750")
        self.title.setWordWrap(True)
        right.addWidget(self.title)
        add = q.QHBoxLayout()
        right.addLayout(add)
        for group in GROUPS:
            button = q.QPushButton("+ " + LABELS[group])
            button.clicked.connect(lambda _, k=group: self.edit(k))
            add.addWidget(button)
        self.tree = q.QTreeWidget()
        self.tree.setHeaderLabels(["Object", "ID", "State"])
        self.tree.setRootIsDecorated(False)
        self.tree.setAlternatingRowColors(True)
        self.tree.setColumnWidth(0, 90)
        self.tree.setColumnWidth(1, 100)
        self.tree.currentItemChanged.connect(self.select)
        self.tree.itemDoubleClicked.connect(lambda *_: self.edit())
        right.addWidget(self.tree, 5)
        actions = q.QHBoxLayout()
        right.addLayout(actions)
        self.place = q.QPushButton("Place / move")
        self.place.setCheckable(True)
        self.place.clicked.connect(self.arm)
        self.modify = q.QPushButton("Edit")
        self.modify.clicked.connect(lambda: self.edit())
        self.delete = q.QPushButton("Delete")
        self.delete.clicked.connect(self.remove)
        for button in (self.place, self.modify, self.delete):
            actions.addWidget(button)
        self.info = q.QPlainTextEdit()
        self.info.setReadOnly(True)
        self.info.setMinimumHeight(155)
        self.info.setStyleSheet("QPlainTextEdit { padding: 6px; }")
        inspect = q.QHBoxLayout()
        self.plate = q.QLabel()
        inspect.addWidget(self.info, 1)
        inspect.addWidget(self.plate)
        right.addLayout(inspect, 4)
        self.checks = q.QPushButton()
        self.checks.clicked.connect(self.validation)
        right.addWidget(self.checks)

        menu = self.menuBar().addMenu("&Installation")
        for label, fn, shortcut in [
            ("New…", self.new, "Ctrl+N"), ("Open…", self.open_file, "Ctrl+O"),
            ("Save", lambda: self.save(), "Ctrl+S"), ("Save as…", lambda: self.save(True), "Ctrl+Shift+S"),
            ("Duplicate…", self.duplicate, "Ctrl+D"), ("Details…", lambda: self.metadata(), ""),
            ("Compare with…", self.compare, "Ctrl+K"),
            ("Generate FreeCAD Model", self.generate_cad, ""), ("Close", self.close, "Ctrl+W")
        ]:
            menu.addAction(label, fn, shortcut)
        self.menuBar().addAction("Save", lambda: self.save())
        self.menuBar().addAction("Duplicate…", self.duplicate)
        self.menuBar().addAction("Compare…", self.compare)
        q.QShortcut("Escape", self, lambda: self.arm(False))
        self.refresh()

    @property
    def uid(self):
        row = self.tree.currentItem()
        return row.text(1) if row else None

    def refresh(self, selected=None):
        self.title.setText(self.plan.data["name"])
        self.setWindowTitle(("* " if self.dirty else "") + (self.path.name if self.path else "Unsaved")
                            + "    •    Site editor    /    Hötting 1824")
        self.tree.blockSignals(True)
        self.tree.clear()
        self.rows = {}
        for uid, item in self.plan.objects.items():
            kind = self.plan.kinds[uid]
            if kind in POINTS:
                status = item["position_source"]
            elif item.get("status") == "unresolved":
                status = "unresolved"
            elif self.plan.lines[uid]["straight_mm"] is None:
                status = "incomplete"
            else:
                status = item.get("status", "planning")
            row = q.QTreeWidgetItem(self.tree, [LABELS[kind], uid, status])
            self.rows[uid] = row
        if self.rows:
            self.tree.setCurrentItem(self.rows.get(selected, next(iter(self.rows.values()))))
        self.tree.blockSignals(False)
        warnings = sum(level == "warning" for level, _, _ in self.plan.issues)
        self.checks.setText(f"Review   ·   {warnings} warnings   /   {len(self.plan.issues)-warnings} incomplete")
        self.select()

    def select(self):
        self.arm(False)
        uid = self.uid
        self.modify.setEnabled(uid is not None)
        self.delete.setEnabled(uid is not None)
        self.place.setEnabled(self.plan.kinds.get(uid) in POINTS)
        self.info.setPlainText(details(self.plan, uid) if uid else "Add a tower or ground anchor.")
        record = self.plan.objects.get(uid, {})
        tower = uid if self.plan.kinds.get(uid) == "towers" else record.get("tower_id")
        plate_preview(self.plate, self.plan, tower, record.get("attachment_id"))
        self.redraw()

    def redraw(self):
        self.map.draw_plan(self.plan, self.uid, {k: v.isChecked() for k,v in self.layers.items()})

    def arm(self, enabled):
        self.placing = self.uid if enabled else None
        self.place.setChecked(enabled)
        message = (f"Click map to place {self.uid} as an orthophoto estimate. Esc cancels. Turn off pan/zoom."
                   if enabled else "Select a row, then Place / move or Edit. Double-click a row to edit.")
        self.statusBar().showMessage(message)

    def click(self, event):
        if event.inaxes != self.map.ax or event.button != 1 or self.nav.mode or event.dblclick:
            return
        if self.placing:
            self.apply(self.plan.moved(self.placing, event.xdata*1000, event.ydata*1000), self.placing)
        else:
            for uid, artist in reversed(self.map.hits):
                if artist.contains(event)[0]:
                    self.tree.setCurrentItem(self.rows[uid])
                    break

    def apply(self, plan, uid=None):
        self.plan, self.dirty = plan, True
        self.refresh(uid)

    def edit(self, group=None):
        old = None if group else self.uid
        group = group or self.plan.kinds[old]
        self.arm(False)
        try:
            if group in POINTS:
                item = self.plan.objects[old] if old else new_point(
                    "", next(iter(self.plan.types)) if group == "towers" else None)
                result = edit_point(self, group, item, old)
            else:
                result = edit_line(self, group, self.plan.objects.get(old, {}), old)
            if result:
                self.apply(*result)
                if old is None and group in POINTS and self.plan.positions[self.uid] is None:
                    self.arm(True)
        except ERRORS as exc:
            self.warn(exc)

    def warn(self, exc):
        q.QMessageBox.warning(self, "Site editor", str(exc))

    def remove(self):
        self.arm(False)
        try:
            changed = self.plan.remove(self.uid)
        except ValueError as exc:
            self.warn(exc)
            return
        if q.QMessageBox.question(self, "Delete", f"Delete {self.uid}?",
                                  defaultButton=q.QMessageBox.No) == q.QMessageBox.Yes:
            self.apply(changed)

    def validation(self):
        dlg = q.QDialog(self)
        dlg.setWindowTitle("Planning review")
        layout = q.QVBoxLayout(dlg)
        notes = q.QPlainTextEdit()
        notes.setReadOnly(True)
        notes.setPlainText("\n".join("    ".join(i) for i in self.plan.issues) or "No configuration issues.")
        layout.addWidget(notes)
        dlg.resize(620, 420)
        dlg.exec_()

    def compare(self):
        other, _ = self.choose()
        if not other:
            return
        dlg = q.QDialog(self)
        dlg.setWindowTitle("Compare local XYZ and straight 3D connections")
        rows = comparison(self.plan, other)
        table = q.QTableWidget(len(rows), 3)
        table.setHorizontalHeaderLabels(["Object", "Current · " + self.plan.data["name"],
                                         "File · " + other.data["name"]])
        table.setEditTriggers(q.QAbstractItemView.NoEditTriggers)
        table.setAlternatingRowColors(True)
        for r, values in enumerate(rows):
            for col, value in enumerate(values):
                table.setItem(r, col, q.QTableWidgetItem(value))
        table.resizeColumnsToContents()
        dlg.resize(940, 530)
        q.QVBoxLayout(dlg).addWidget(table)
        dlg.exec_()

    def choose(self):
        path, _ = q.QFileDialog.getOpenFileName(self, "Select installation", str(CONFIGS), "JSON (*.json)")
        if path:
            try:
                return Installation.load(path, types=self.plan.types, prop=self.plan.property), Path(path).resolve()
            except ERRORS as exc:
                self.warn(exc)
        return None, None

    def save(self, save_as=False):
        target = self.path
        if save_as or not target:
            path, _ = q.QFileDialog.getSaveFileName(
                self, "Save installation", str(CONFIGS / (Path(self.plan.data["id"]).name + ".json")),
                "JSON (*.json)", options=q.QFileDialog.DontConfirmOverwrite)
            if not path:
                return False
            target = Path(path)
            if not target.suffix:
                target = target.with_suffix(".json")
            target = target.resolve()
            if target.exists() and q.QMessageBox.question(
                    self, "Overwrite", f"Replace {target}?", defaultButton=q.QMessageBox.No) != q.QMessageBox.Yes:
                return False
        try:
            self.plan.save(target)
        except ERRORS as exc:
            self.warn(exc)
            return False
        self.path, self.dirty = target, False
        self.refresh(self.uid)
        self.statusBar().showMessage("Saved " + str(target))
        return True

    def may_replace(self):
        if not self.dirty:
            return True
        box = q.QMessageBox
        choice = box.question(self, "Unsaved work", "Save changes to " + self.plan.data["name"] + "?",
                              box.Save | box.Discard | box.Cancel, box.Cancel)
        return choice == box.Discard or (choice == box.Save and self.save())

    def open_file(self):
        if self.may_replace():
            plan, path = self.choose()
            if plan:
                self.plan, self.path, self.dirty = plan, path, False
                self.refresh()

    def metadata(self, mode="Details"):
        form = Form(self, mode)
        data = self.plan.data if mode != "New" else new_config("", "")
        form.add("id", "Installation ID", "" if mode == "Duplicate" else data["id"])
        form.add("name", "Name", data["name"] + (" copy" if mode == "Duplicate" else ""))
        form.text_area("description", "Description", data["description"])
        form.text_area("notes", "Notes", data.get("notes", ""))

        def build():
            values = {key: form.value(key) for key in form.fields}
            if mode == "Duplicate":
                base = self.plan.duplicate(values["id"], values["name"]).data
            else:
                base = data
            return self.plan.revised(dict(base, **values))
        changed = form.submit(build)
        if changed:
            if mode != "Details":
                self.path = None
            self.apply(changed, self.uid)

    def duplicate(self):
        if self.dirty:
            box = q.QMessageBox
            choice = box.question(self, "Duplicate current plan",
                                  "Save the original before copying? No keeps edits in the copy only.",
                                  box.Yes | box.No | box.Cancel, box.Cancel)
            if choice == box.Cancel or (choice == box.Yes and not self.save()):
                return
        self.metadata("Duplicate")

    def new(self):
        if self.may_replace():
            self.metadata("New")

    def generate_cad(self):
        if self.dirty or not self.path:
            q.QMessageBox.information(self, "Unsaved installation", "Save your changes before generating CAD.")
            return
        if getattr(self, "cad_job", None):
            return
        job = self.cad_job = QProcess(self)
        job.setProcessChannelMode(QProcess.MergedChannels)
        self.statusBar().showMessage("Generating and checking FreeCAD model…")

        def finish(code, *_):
            self.statusBar().clearMessage()
            self.cad_job = None
            log = bytes(job.readAllStandardOutput()).decode(errors="replace").strip()
            job.deleteLater()
            if code or not log:
                q.QMessageBox.warning(self, "Generation failed", log[-2000:] or job.errorString())
                return
            path = log.splitlines()[-1]
            box = q.QMessageBox(self)
            box.setWindowTitle("Generated FreeCAD model")
            box.setTextFormat(Qt.PlainText)
            box.setText(f"{path}\n\nOpen with the desktop CAD viewer?")
            issues = [row for row in log.splitlines() if row.startswith(("warning  ", "incomplete  "))]
            if issues:
                box.setInformativeText(f"{len(issues)} planning or incomplete items. Review Details.")
                box.setDetailedText("\n".join(issues))
            box.setStandardButtons(q.QMessageBox.Open | q.QMessageBox.Close)
            if box.exec_() == q.QMessageBox.Open and not QDesktopServices.openUrl(QUrl.fromLocalFile(path)):
                q.QMessageBox.warning(self, "No file association", "Open this file in FreeCAD\n" + path)

        job.finished.connect(finish)
        job.errorOccurred.connect(lambda error: finish(1) if error == QProcess.FailedToStart else None)
        job.start("bash", [str(Path(__file__).with_name("generate_installation.sh")), str(self.path)])

    def closeEvent(self, event):
        if getattr(self, "cad_job", None):
            q.QMessageBox.information(self, "Generating CAD", "Wait for generation to finish before closing.")
            event.ignore()
            return
        if self.may_replace():
            event.accept()
        else:
            event.ignore()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", nargs="?", default=EXISTING)
    args = parser.parse_args()
    if sys.platform.startswith("linux") and not os.getenv("QT_QPA_PLATFORM"):
        # Qt's xcb plugin aborts the process if there is no reachable display.
        from matplotlib import _c_internal_utils
        if not _c_internal_utils.display_is_valid():
            parser.error("No accessible display. Run in a desktop session or use validate_installation.py.")
    app = q.QApplication([sys.argv[0]])
    try:
        window = Editor(args.path)
    except (*ERRORS, RuntimeError) as exc:
        parser.error(str(exc))
    screen = app.primaryScreen().availableGeometry()
    window.resize(min(1050, screen.width()-40), min(850, screen.height()-80))
    window.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
