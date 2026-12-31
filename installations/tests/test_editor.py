"""Simulated Qt input against the real Matplotlib QtAgg canvas and modal forms."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from PyQt5.QtCore import QPoint, QTimer, Qt
from PyQt5.QtTest import QTest
from site_editor import Editor, Form, Installation, comparison, q


class EditorTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = q.QApplication.instance() or q.QApplication([])

    def setUp(self):
        self.editor = Editor()
        self.editor.show()
        self.app.processEvents()

    def tearDown(self):
        self.editor.dirty = False
        self.editor.close()
        self.app.processEvents()

    def click_at(self, x, y):
        canvas = self.editor.map
        px, py = canvas.ax.transData.transform((x,y))
        r = canvas.device_pixel_ratio
        QTest.mouseClick(canvas, Qt.LeftButton, pos=QPoint(round(px/r), round(canvas.height()-py/r)))
        self.app.processEvents()

    def form(self, action, **entries):
        # Record failures here because uncaught exceptions in Qt slots abort Python.
        failures = []
        def interact():
            dlg = self.app.activeModalWidget()
            try:
                self.assertIsInstance(dlg, Form)
                for key, value in entries.items():
                    field = dlg.fields[key]
                    if isinstance(field, q.QComboBox):
                        index = max(field.findData(value), field.findText(value))
                        self.assertGreaterEqual(index, 0)
                        field.setCurrentIndex(index)
                    else:
                        field.selectAll()
                        QTest.keyClicks(field, value)
                buttons = dlg.findChild(q.QDialogButtonBox)
                buttons.button(q.QDialogButtonBox.Ok).click()
            except Exception as exc:
                failures.append(exc)
                dlg.reject()
        QTimer.singleShot(0, interact)
        action()
        self.app.processEvents()
        if failures:
            raise failures[0]

    def test_map_navigation_and_edit(self):
        e = self.editor
        initial = e.plan.positions["A"]
        e.place.click()
        for mode in (e.nav.pan, e.nav.zoom):
            mode()
            self.click_at(60,50)
            self.assertEqual(e.plan.positions["A"], initial)
            mode()
        self.click_at(60,50)
        self.assertAlmostEqual(e.plan.positions["A"][0], 60000, delta=250)
        self.assertAlmostEqual(e.plan.positions["A"][1], 50000, delta=250)
        self.assertFalse(e.place.isChecked())
        e.tree.setCurrentItem(e.rows["B"])
        self.click_at(60,50)
        self.assertEqual(e.uid,"A")
        self.form(e.modify.click, id="T1", x_mm="61001.25", y_mm="52020", mode="manual",
                  manual="305", rotation_deg="90", source="field_measurement")
        self.assertEqual(e.plan.positions["T1"], (61001.25,52020,305))
        self.assertEqual(e.plan.objects["AB"]["start"]["tower_id"], "T1")
        e.place.click()
        self.click_at(63,55)
        self.assertEqual(e.plan.positions["T1"][2], 305)
        self.assertIn("orthophoto_estimate", e.info.toPlainText())
        e.layers["neighbours"].click()
        self.assertTrue(e.map.neighbours.get_visible())
        e.place.click()
        e.activateWindow()
        self.app.processEvents()
        QTest.keyClick(e, Qt.Key_Escape)
        self.assertIsNone(e.placing)
        with patch.object(q.QMessageBox, "question", return_value=q.QMessageBox.Cancel):
            self.assertFalse(e.close())
            e.new()
        self.assertIn("T1", e.plan.objects)

    def test_decimal_anchor_ids(self):
        e = self.editor
        original = e.plan
        ids = ("A1.0", "A1.1", "A4.0", "A4.1")
        for i, uid in enumerate(ids):
            x = 50 + 6*i
            e.tree.setCurrentItem(e.rows[uid])
            self.form(e.modify.click, x_mm=str(x*1000), y_mm="50000")
            e.tree.setCurrentItem(e.rows["Guy_" + uid])
            self.assertIn(uid, e.info.toPlainText())
            self.click_at(x, 50)
            self.assertEqual(e.uid, uid)
        labels = {t.get_text() for t in e.map.ax.texts}
        rows = {name: (new, old) for name, new, old in comparison(e.plan, original)}
        for uid in ids:
            self.assertIn(uid, labels)
            self.assertNotEqual(*rows["Anchor " + uid])
            self.assertIn(uid, rows["Guy line Guy_" + uid][0])

    def test_connection_dialogs(self):
        e = self.editor
        self.form(lambda: e.edit("towers"), id="C", tower_type="planning")
        self.assertEqual(e.placing, "C")
        self.click_at(61,56)
        self.form(lambda: e.edit("highlines"), id="AC", Startpoint="highline_pos_x", End="C")
        self.assertIsNone(e.plan.lines["AC"]["straight_mm"])
        self.form(lambda: e.edit("ground_anchors"), id="G", x_mm="63000", y_mm="51200")
        self.assertEqual(e.plan.objects["G"]["position_source"], "user_defined")
        self.form(lambda: e.edit("guy_lines"), id="G1", From="B", Frompoint="guy_B1", anchor="G")
        self.assertEqual(e.plan.objects["G1"]["anchor_id"], "G")
        e.tree.setCurrentItem(e.rows["G"])
        with patch.object(q.QMessageBox,"warning") as warn:
            e.delete.click()
            warn.assert_called_once()
        e.tree.setCurrentItem(e.rows["G1"])
        with patch.object(q.QMessageBox,"question",return_value=q.QMessageBox.Yes):
            e.delete.click()
        self.assertNotIn("G1",e.plan.objects)

    def test_plate_layout_and_exclusive_warning(self):
        e = self.editor
        e.tree.setCurrentItem(e.rows["Guy_B4"])
        self.app.processEvents()
        self.assertIn("B4 · Right edge, near centre", e.info.toPlainText())
        self.assertTrue(e.plate.isVisible())
        self.assertFalse(e.plate.pixmap().isNull())
        self.form(e.modify.click, Frompoint="highline_neg_x")
        self.assertIn("highline-only", e.info.toPlainText())
        self.form(e.modify.click, Frompoint="guy_B4")
        self.assertNotIn("highline-only", e.info.toPlainText())
        self.form(lambda: e.edit("towers"), id="example", attachment_layout="lineplan_A")
        self.assertIn("guy_A1.1", e.plan.attachments["example"])

    def test_generate_saved_only(self):
        e = self.editor
        initial = e.plan
        with patch("site_editor.QProcess") as job, patch.object(q.QMessageBox, "information") as info:
            e.dirty = True
            e.generate_cad()
            info.assert_called_once()
            job.assert_not_called()
            self.assertTrue(e.dirty)
            self.assertIs(e.plan, initial)
            e.dirty = False
            e.generate_cad()
            job.return_value.start.assert_called_once_with(
                "bash", [str(Path(__file__).resolve().parents[1]/"scripts/generate_installation.sh"), str(e.path)])
            e.cad_job = None

    def test_files(self):
        e = self.editor
        self.form(e.duplicate, id="alternative", name="Test copy")
        self.assertIsNone(e.path)
        self.assertTrue(e.dirty)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"branch.json"
            with patch.object(q.QFileDialog, "getSaveFileName", return_value=(str(path),"")):
                self.assertTrue(e.save())
            self.assertFalse(e.dirty)
            self.assertEqual(Installation.load(path).data, e.plan.data)
            self.form(e.new, id="fresh", name="Empty")
            self.assertFalse(e.plan.objects)
            self.assertEqual(len(comparison(e.plan, Installation.load(path))), 27)
            with patch.object(q.QMessageBox, "question", return_value=q.QMessageBox.Discard), \
                 patch.object(q.QFileDialog, "getOpenFileName", return_value=(str(path),"")):
                e.open_file()
            self.assertEqual(e.plan.data["id"], "alternative")
            self.assertFalse(e.dirty)
