#!/usr/bin/env python3
"""C++/Python unit, schema, option-registry and mesh contracts (no MPI initialization)."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT));sys.path.insert(0,str(ROOT/'scripts'))
from talus.case import resolve,schema_check
from talus.units import Units
from generate_case_reference import outputs,registry
import numpy as np


def read_msh(path):
    points=[];cells=[];faces={}
    with Path(path).open() as f:
        line=next(f)
        while line.strip()!='$Nodes':line=next(f)
        for _ in range(int(next(f))):points.append([float(x) for x in next(f).split()[1:]])
        while next(f).strip()!='$Elements':pass
        for _ in range(int(next(f))):
            row=list(map(int,next(f).split()));n=row[2];tag=row[3];ids=[x-1 for x in row[3+n:]]
            if row[1]==2:faces[tuple(sorted(ids))]=tag
            if row[1]==4:cells.append([*ids,tag])
    return np.array(points),np.array(cells),faces

class CaseTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.directory=Path(self.temp.name)
        self.path=self.directory/'case.toml'
    def read(self,text):
        self.path.write_text(text);return resolve(self.path)
    def test_units_all_kinds(self):
        for density,temperature in ((5.,10.),(.001,1000.),(1e6,.03)):
            result=self.read(f'[normalization]\nnumber_density_cm3={density!r}\ntemperature_ev={temperature!r}\n')
            units=Units(density*1e6,temperature)
            for kind in units.symbols:
                self.assertTrue(math.isclose(result['scales'][kind],units.factor(kind),rel_tol=1e-12),kind)
    def test_unknown_and_units(self):
        for text in ('[unknown]\nx=1','[run]\ndt_seconds=1','[run]\ndt_s="1 us"','[run]\ndt_s=1e-7',
                     '[mesh.wrong]\n','[mesh]\nparts=[{kind="slab"},"invalid"]','[particles.species.distribution]\nnumber_density=5',
                     '[normalization]\nnumber_density_cm3=5\ntemperature_ev=10\n[run]\ndt_s=1e-7\ndt=.01'):
            with self.subTest(text=text),self.assertRaises(ValueError):self.read(text)
    def test_solver_and_weight(self):
        r=self.read('''[normalization]
number_density_cm3=5.0
temperature_ev=10.0
[run]
dt=0.01
end_time=0.2
[output]
interval=0.05
[solver]
ksp_rtol=1e-8
ksp_atol=1e-14
ksp_max_it=100
pc_gamg_threshold=0.02
direct_max_dofs=1000
bem_matrix_free=true
[solver.exterior]
ksp_type="gmres"
ksp_max_it=123
[solver.petsc]
pc_gamg_agg_nsmooths=1
[[particles.species]]
name="electron"
[particles.species.sampling]
particles_per_reference_volume=100
reference_volume_m3=1.0
''')
        o=r['options'];self.assertEqual(o['-steps'],'20');self.assertEqual(o['-output_every'],'5');self.assertEqual(o['-exterior_ksp_max_it'],'123')
        self.assertAlmostEqual(float(o['-species_0_weight']),1/(100*r['scales']['length']**3),places=15)
        for extra in ('\nweight=0.1','\nreference_volume=1.0'):
            with self.assertRaises(ValueError):self.read(self.path.read_text()+extra)
    def test_registry_and_generated_docs(self):
        for p,text in outputs().items():self.assertEqual((ROOT/p).read_text(),text,p)
        names=[r['option'] for r in registry() if r['option']]
        patterns=[re.compile(re.escape(n).replace('<i>',r'\d+').replace('<tag>',r'\d+').replace('<prefix>',r'.*')) for n in names]
        for directory in ('src','include'):
            for path in (ROOT/directory).rglob('*'):
                if path.suffix not in ('.cpp','.hpp') or path.name=='options.cpp':continue
                self.assertNotRegex(path.read_text(),r'PetscOptions(?:Get(?:Int|Real|Bool|String)(?:Array)?|HasName)\(',str(path))
        for filename in ('main.cpp','run_options.cpp','simulation.cpp','verification_modes.cpp','models.cpp','field.cpp','verification.cpp'):
            source=(ROOT/'src'/filename).read_text()
            self.assertNotRegex(source,r'PetscOptions(?:Get(?:Int|Real|Bool|String)(?:Array)?|HasName)\(')
            # All complete option literals in readers must be registered. Prefix
            # assembly is additionally checked by registered_option at runtime.
            for name in re.findall(r'"(-[a-z][a-z0-9_]+)"',source):
                if name.endswith('_') or name in ('-o','-case'):continue
                self.assertTrue(any(p.fullmatch(name) for p in patterns),(filename,name))
        proc=subprocess.run([os.environ['TALUS_CASE_TOOL'],'--registry'],capture_output=True,text=True,check=True)
        for name in names:self.assertIn(name,proc.stdout)
    def test_examples_and_cavity_options(self):
        for path in list((ROOT/'cases').glob('*.toml'))+list((ROOT/'cases/geometry').glob('*.toml')):
            if 'invalid' in path.name or 'rejected' in path.name:
                with self.subTest(path=path.name),self.assertRaises(ValueError):resolve(path)
                continue
            with self.subTest(path=path.name):schema_check(path);resolve(path)
        c3=ROOT.parents[1]/'wt/C3/cavity3'
        if not c3.exists():return # portable suite also works without review artifacts
        for case,reference in [('cavity_paper','paper008'),('cavity_emses','n002'),('cavity_emses_pe','pe002')]:
            o=resolve(ROOT/f'cases/{case}.toml')['options'];error=0.
            for line in (c3/f'opts/{reference}.opts').read_text().splitlines():
                line=line.split('#')[0].strip()
                if not line:continue
                k,_,v=line.partition(' ')
                if k=='-mesh':continue
                actual=o[k]
                try:
                    a=np.array(actual.split(','),float);b=np.array(v.split(','),float)
                    np.testing.assert_allclose(a,b,rtol=1e-12,atol=0,err_msg=k)
                    error=max(error,float(np.max(np.abs(a-b)/np.maximum(np.abs(b),1e-300))))
                except ValueError:self.assertEqual(actual,v)
            print('CAVITY_OPTIONS',case,'max_relative_error',error)
    def test_mesh_python_equality(self):
        from talus.meshing.make_terrain import read_scene
        from talus.meshing.terrain_mesh import kuhn
        for name in ('terrain_cavity','terrain_trench'):
            path=ROOT/f'cases/geometry/{name}.toml';out=self.directory/(name+'.msh')
            subprocess.run([os.environ['TALUS_CASE_TOOL'],str(path),'--mesh',str(out)],capture_output=True,text=True,check=True)
            cpp=read_msh(out);py=kuhn(read_scene(path));np.testing.assert_array_equal(cpp[0],py[0]);np.testing.assert_array_equal(cpp[1],np.column_stack((py[1],py[2])))
            expected={tuple(sorted(f)):int(tag) for f,tag in zip(py[3],py[4])};self.assertEqual(cpp[2],expected)
            print('MESH_EQUAL',name,len(cpp[0]),len(cpp[1]))
    def test_settings_without_effect_are_refused(self):
        ground='[mesh]\nsurface_size=0.5\n[domain]\nbox_min=[0.0,0.0,-2.0]\nbox_max=[4.0,4.0,4.0]\n[[mesh.parts]]\nkind="ground"\nname="ground"\n'
        pit='[[mesh.parts]]\nkind="rectangular_pit"\nname="pit"\ncenter=[2.0,2.0]\nsize=[1.0,1.0]\ndepth=1.0\n'
        units='[normalization]\nnumber_density_cm3=5.0\ntemperature_ev=10.0\n'
        for text,message in [('[domain]\nbox_max=[2.0,1.0,1.0]\n','unit cube'),
                             ('[domain]\nboundary="open"\n','open only with fields.free_space'),
                             ('[mesh.boundary_models]\ntop="open"\n','side of the slab is fixed'),
                             ('[fields]\nfree_space=true\n[mesh.boundary_models]\nsides="wall"\n','side of the slab is open'),
                             (ground+'[mesh.boundary_models]\nsides="fixed"\n','sides must be wall/open'),
                             (ground+pit+'surface_model="conductor"\n','part of the ground'),
                             (units+ground.replace('surface_size=0.5\n','grid_in_metres=true\n').replace('box_min','box_min_m').replace('box_max','box_max_m'),'sizing'),
                             ('[run]\nrestart="state.h5"\nend_time=1.0\n','dt from the state'),
                             ('[run]\nrestart="state.h5"\n[output]\ninterval=0.1\n','dt from the state')]:
            with self.subTest(text=text),self.assertRaisesRegex(ValueError,message):self.read(text)
        self.read('[domain]\nbox_min=[0.0,0.0,0.0]\nbox_max=[1.0,1.0,1.0]\n')
        self.read('[mesh.boundary_models]\ntop="fixed"\nbottom="fixed"\nsides="wall"\n')
        self.read('[mesh]\nfile="other.msh"\n[domain]\nbox_max=[2.0,1.0,1.0]\n')
        self.read('[run]\nrestart="state.h5"\nsteps=10\n[output]\nevery=2\n')
        r=self.read(ground+pit+'surface_model="insulator"\n');self.assertEqual(r['surfaces']['pit'],r['surfaces']['ground'])
        r=self.read(ground+'surface_model="conductor"\n'+pit);self.assertEqual((r['surfaces']['ground'],r['surfaces']['pit']),(100,100))
    def test_names_that_share_a_tag(self):
        text='[domain]\nbox_max=[4.0,4.0,4.0]\nboundary="open"\n[mesh]\nsurface_size=0.5\n[[mesh.parts]]\nkind="sphere"\nname="ball"\ncenter=[2.0,2.0,2.0]\nradius=1.0\n'
        text+='[[particles.species]]\nname="electron"\n[particles.species.inflow]\nsurfaces=["top","sides","bottom"]\n'
        self.assertEqual(self.read(text)['options']['-species_0_inflow_tags'],'50')
        self.assertEqual(self.read(text+'[mesh.boundary_models]\nbottom="fixed"\n')['options']['-species_0_inflow_tags'],'50,10')
    def test_fixed_face_of_an_open_box(self):
        box='[domain]\nbox_min=[0.0,0.0,-2.0]\nbox_max=[4.0,4.0,4.0]\nboundary="open"\n[mesh]\nsurface_size=0.5\nbulk_size=1.0\nmode="{mode}"\n[mesh.boundary_models]\nbottom="fixed"\n'
        parts={'auto':'[[mesh.parts]]\nkind="sphere"\nname="ball"\ncenter=[2.0,2.0,1.0]\nradius=1.0\n','kuhn':'[[mesh.parts]]\nkind="ground"\nname="ground"\n'}
        for mode,shape in parts.items():
            result=self.read(box.format(mode=mode)+shape);out=self.directory/(mode+'.msh')
            self.assertEqual(result['surfaces']['bottom'],10)
            subprocess.run([os.environ['TALUS_CASE_TOOL'],str(self.path),'--mesh',str(out)],capture_output=True,text=True,check=True)
            points,_,faces=read_msh(out)
            for face,tag in faces.items():
                if tag==30:continue
                with self.subTest(mode=mode):self.assertEqual(tag,10 if np.all(points[list(face),2]==-2) else 50)
    def test_size_of_the_ground(self):
        text='[domain]\nbox_min=[0.0,0.0,-2.0]\nbox_max=[8.0,8.0,8.0]\n[mesh]\nsurface_size=0.5\nbulk_size=2.0\n[[mesh.parts]]\nkind="sphere"\nname="ball"\ncenter=[4.0,4.0,3.0]\nradius=1.0\n[[mesh.parts]]\nkind="ground"\nname="ground"\n'
        mesh=self.read(text)['scene']['mesh'];self.assertEqual(mesh['surface_size'],.5);self.assertNotIn('surface_size',mesh['parts'][0])
        mesh=self.read(text+'surface_size=1.0\n')['scene']['mesh'];self.assertEqual((mesh['surface_size'],mesh['parts'][0]['surface_size']),(1.,.5))
    def test_cache_and_part_generator(self):
        base='''[domain]
box_min=[0.0,0.0,0.0]
box_max=[1.0,1.0,1.0]
[mesh]
mode="gmsh"
[[mesh.parts]]
name="sphere"
kind="sphere"
center=[0.5,0.5,0.5]
radius=0.1
generator="auto"
'''
        r=self.read(base);self.assertEqual(r['mesh_mode'],'gmsh');self.assertEqual(r['surfaces']['sphere'],30)
        self.assertEqual(r['cache_key'],self.read(base+'\n[memo]\nnote="anything"')['cache_key'])
        self.assertNotEqual(r['cache_key'],self.read(base.replace('radius=0.1','radius=0.2'))['cache_key'])
        with self.assertRaises(ValueError):self.read(base.replace('generator="auto"','generator="builtin"'))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--tool',required=True);args,remaining=parser.parse_known_args();os.environ['TALUS_CASE_TOOL']=str(Path(args.tool).resolve())
    unittest.main(argv=[sys.argv[0],*remaining],verbosity=2)
