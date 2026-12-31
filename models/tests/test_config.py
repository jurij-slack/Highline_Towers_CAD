import json, math, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def load(name): return json.loads((ROOT/'config'/f'{name}.json').read_text())
class ConfigTests(unittest.TestCase):
 def test_stack_and_tubes(self):
  g=load('geometry'); types=load('truss_types')
  self.assertEqual([(s['type'],s['length_mm']) for s in g['sections']],[('H34V',3000),('H34V',4000),('X34V',5000)])
  for v in types.values():
   for prefix in ('chord','brace'):
    self.assertGreater(v[prefix+'_wall_mm'],0); self.assertGreater(v[prefix+'_od_mm'],2*v[prefix+'_wall_mm'])
 def test_plate(self):
  p=load('geometry')['plate']; self.assertEqual(p['size_mm'],[350,350,20]); self.assertEqual(p['hole_diameter_mm'],12)
  self.assertEqual({tuple(x) for x in p['holes_mm']},{(-149,-149),(-149,149),(149,-149),(149,149)})
 def test_anchors(self):
  a=load('ground_anchors'); self.assertEqual(len({x['id'] for x in a}),len(a)); self.assertEqual({x['id'] for x in a},{'A1','A2','A3','A4','B1','B2','B3','B4','B5','B6'})
 def test_bungees(self):
  b=load('geometry')['bungee']; self.assertEqual((b['unstretched_length_mm'],b['maximum_length_mm']),(1800,4000)); self.assertTrue(0<b['current_length_mm']<b['maximum_length_mm'])
if __name__=='__main__': unittest.main()
