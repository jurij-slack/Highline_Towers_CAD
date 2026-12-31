"""Small independent fixtures for the installation-neutral grid API."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

from site_coordinates import MODEL, Terrain, to_geographic, to_local
from prepare_terrain import request, grid_mesh, window, source, split_line


class SiteTests(unittest.TestCase):
    def test_axes(self):
        origin = np.array([77700.,235850.,577.])
        offsets = to_local(origin+np.eye(3),origin)
        np.testing.assert_array_equal(offsets,np.eye(3)*1000)
        self.assertGreater(np.linalg.det(offsets),0)
        np.testing.assert_allclose(to_geographic([1250,-8020,500],origin),
                                   [77701.25,235841.98,577.50],atol=1.e-9,rtol=0)
        np.testing.assert_allclose(to_local([77703.,235848.25,576.9],origin),
                                   [3000,-1750,-100],atol=1.e-6,rtol=0)

    def test_window(self):
        ds = source("dgm")
        with patch.dict(MODEL["extent"],mode="automatic",automatic_margin_m=25):
            self.assertEqual(request(),[77717,235849,77815,235995])
        with patch.dict(MODEL["extent"],mode="explicit",east_m=77730):
            with self.assertRaisesRegex(ValueError,"excludes"):
                request()
        _,bounds = window(ds,[77717.1,235849.4,77815.2,235995.01],True)
        self.assertEqual(bounds,[77717,235849,77815.5,235995.5])
        with self.assertRaisesRegex(ValueError,"Insufficient coverage"):
            window(ds,[77717,235849,77815,236000],True,1)

    def test_mask_and_interpolation(self):
        # NW, NE, SW all zero. SE rises by one metre. Bilinear centre would give .25.
        z = np.array([[0.,0.,np.nan],[0.,1.,0.]])
        points,faces,rc,ok = grid_mesh(z,[0,0,2,1],1.)
        self.assertEqual((len(points),len(faces)),(4,2))
        np.testing.assert_array_equal(ok,[[True,False]])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"m.npz"
            np.savez(path,height_m=z,bounds_m=[0,0,2,1],origin_m=[0,0,0],spacing_m=1.)
            t = Terrain(path)
        self.assertAlmostEqual(t.geographic([.5,.5]),.5)
        np.testing.assert_allclose(t.local([[750,800],[250,200],[0,0]]),[200,250,0])
        with self.assertRaisesRegex(ValueError,"Invalid terrain"):
            t.geographic([1.5,.5])
        with self.assertRaisesRegex(ValueError,"Outside"):
            t.local([-.1,0])

    def test_corners_and_drape(self):
        t = Terrain()
        corners = [[t.w,t.n],[t.e,t.s]]
        np.testing.assert_allclose(t.geographic(corners),[t.z[0,0],t.z[-1,-1]])
        line = np.array([[t.w+.1,t.n-.4],[t.w+.4,t.n-.1]])
        points = split_line(line,t)
        self.assertEqual(len(points),3)
        np.testing.assert_allclose(to_geographic(points)[1,:2],[t.w+.25,t.n-.25],rtol=0,atol=1e-8)
