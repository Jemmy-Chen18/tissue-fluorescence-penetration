"""Reproducible checks using generated arrays, with no external image files."""
from pathlib import Path
import sys
import json
import unittest
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from PIL import Image
import tifffile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import matched
import sections

class Tests(unittest.TestCase):
    def test_endpoints(self):
        def depth(v):
            return sections.endpoint(np.array(v),10*np.arange(len(v)),5)
        self.assertEqual(depth([8,6,3,2,2,6])[0],10)
        self.assertEqual(depth([2,4,1])[1],"below_threshold")
        self.assertEqual(depth([8,6,1,1])[1],"short_tail")
        self.assertEqual(depth([8,6,5])[2],20)
        self.assertEqual(depth([9,3,2,6,2,2,2])[0],30)

    def test_statistics(self):
        self.assertEqual(matched.sign_flip(np.array([1.,2.,3.])),.25)
        self.assertEqual(matched.sign_flip(np.array([1.,-1.])),1)
        self.assertTrue(np.isnan(matched.sign_flip(np.ones(18))))
        self.assertAlmostEqual(matched.friedman(pd.DataFrame([[2,4,7]]*3))['p'],1/36)
        self.assertEqual(matched.friedman(pd.DataFrame([[5,5,5]]*3))['p'],1)
        np.testing.assert_allclose(matched.holm([dict(p=i) for i in (.3,.01,.04)]).p_holm,[.3,.03,.08])

    def test_matching(self):
        rows=[(1,35,'X',7),(1,35,'X',9),(1,35,'Y',10),(2,35,'Y',15),
              (2,35,'X',9),(2,35,'Z',50)]
        df=pd.DataFrame(rows,columns=matched.KEY+['depth_um'])
        df['intensity_DN']=df.depth_um
        df.loc[4,'intensity_DN']=np.nan
        out=matched.summarize(df)
        z=out['paired'].set_index('metric')
        self.assertEqual(z.loc['depth_um','delta'],3)
        self.assertEqual(z.loc['intensity_DN','n'],1)
        self.assertTrue(np.isnan(z.loc['intensity_DN','p']))

    def test_stack(self):
        def run(*args):
            with patch.object(sys,'argv',['sections.py',*map(str,args),'--pixel-um','2','--white','800']):
                sections.main()
        with TemporaryDirectory() as tmp:
            src=Path(tmp)/"source"
            src.mkdir()
            prep=src.parent/"annotations"
            out=src.parent/"results"
            for j in range(2):
                img=np.full((640,320),12,dtype="uint16")
                for y in (35,235,435):
                    img[y:y+52+10*j,20:300]=320
                tifffile.imwrite(src/f"synthetic{j}.tif",img)
            run("prepare",src,prep)
            cfg=json.loads((prep/"template.json").read_text())
            for j,m in enumerate(cfg):
                m.update(group=1+j,section_um=25,background_px=[[1,1,15,15]])
                for i,s in enumerate(m["strips"]):
                    y=35+200*i
                    s.update(xy_px=[[35,y],[285,y]],limit_um=320,donor=f"code{(i+j)%3}")
            reviewed=prep/"reviewed.json"
            reviewed.write_text(json.dumps(cfg))
            args=["--manifest",reviewed,"--threshold",150,"--sensitivity",110,170,
                  "--crop",350,640,"--paired","--confirm-comparable"]
            run("run",src,out,*args)
            pair=pd.read_csv(out/"paired.csv").iloc[0]
            self.assertEqual(pair.delta,20)
            self.assertEqual(pair.n,3)
            self.assertTrue((out/"report.html").is_file())
            with Image.open(out/"1_gray.png") as gray,Image.open(out/"1_green.png") as green:
                np.testing.assert_array_equal(np.array(gray),np.array(green.convert('RGB'))[:,:,1])
            with self.assertRaises(ValueError):
                run("run",src,out,*args)
            cfg[0]['sha256']="changed"
            reviewed.write_text(json.dumps(cfg))
            with self.assertRaisesRegex(ValueError,"Image changed"):
                run("run",src,src.parent/"invalid",*args)

if __name__=="__main__":
    unittest.main()
