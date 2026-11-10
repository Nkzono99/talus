"""Independent geometry/topology checks of the built-in C++ mesher."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np
from test_cases import read_msh

SHAPES={'sphere':'radius=0.2', 'ellipsoid':'radii=[0.22,0.16,0.2]',
        'box':'size=[0.4,0.3,0.35]', 'cylinder':'radius=0.18\nheight=0.4'}

def scene(kind='sphere',h=.08,model='insulator',ground=False,rotation=(15.,20.,30.),z=.5):
    return f'''[domain]
box_min=[0.0,0.0,{'-0.3' if ground else '0.0'}]
box_max=[1.0,1.0,1.0]
periodic_axes=['x','y']
[mesh]
surface_size={h}
bulk_size=0.18
''' + ('''[[mesh.parts]]
kind='ground'
name='ground'
''' if ground else '') + f'''[[mesh.parts]]
kind='{kind}'
name='body'
center=[0.5,0.5,{z}]
rotation={list(rotation)}
surface_model='{model}'
{SHAPES[kind]}
'''

def generate(directory,text,name='case'):
    path=Path(directory)/f'{name}.toml';path.write_text(text);mesh=path.with_suffix('.msh')
    run=subprocess.run([os.environ['PLASMASIM_CASE_TOOL'],str(path),'--mesh',str(mesh)],capture_output=True,text=True)
    assert run.returncode==0, run.stderr
    return read_msh(mesh),json.loads(run.stdout)

def metrics(mesh):
    p,c,faces=mesh;x=p[c[:,:4]];mat=c[:,4]
    determinant=np.einsum('ij,ij->i',x[:,1]-x[:,0],np.cross(x[:,2]-x[:,0],x[:,3]-x[:,0]))
    assert np.all(determinant>0),'inverted or degenerate cell'
    normals=[]
    for i in range(4):
        a,b,d=(i+1)%4,(i+2)%4,(i+3)%4
        n=np.cross(x[:,b]-x[:,a],x[:,d]-x[:,a]);s=np.einsum('ij,ij->i',n,x[:,i]-x[:,a])>0;n[s]*=-1
        normals.append(n/np.linalg.norm(n,axis=1)[:,None])
    angles=np.array([np.degrees(np.arccos(np.clip(-np.einsum('ij,ij->i',normals[i],normals[j]),-1,1))) for i in range(4) for j in range(i)])
    surface=np.array([f for f,t in faces.items() if t in (30,100)],dtype=int).reshape(-1,3)
    tri=p[surface];area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1).sum()/2
    return dict(cells=len(c),minimum=float(angles.min()),maximum=float(angles.max()),volume=float(determinant[mat==2].sum()/6),area=float(area))

def conformity(mesh,periodic=True):
    p,c,faces=mesh;owners={}
    for tet in c:
        for i in range(4):
            f=tuple(sorted(np.delete(tet[:4],i)))
            owners.setdefault(f,[]).append(tet[4])
    for f,mats in owners.items():
        assert len(mats) in (1,2),'nonmanifold face'
        if len(set(mats))==2:assert faces.get(f)==30,'dropped dielectric interface tag'
        if faces.get(f)==30:assert len(mats)==2 and set(mats)=={1,2},'nonconforming interface'
        if faces.get(f)==100:assert len(mats)==1 and mats[0] in (1,2),'conductor must be a hole'
        if len(mats)==1 and f not in faces:
            assert periodic and any(np.all(p[list(f),a]==s) for a in (0,1) for s in (0,1)),'interior crack'
    assert set(faces)<=set(owners),'orphan tagged face'

class BuiltinTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.directory=Path(self.temp.name)
    def test_shapes_quality_conformity(self):
        for shape in SHAPES:
            with self.subTest(shape=shape):
                mesh,r=generate(self.directory,scene(shape));q=metrics(mesh);conformity(mesh)
                self.assertEqual(r['generator_used'],'builtin');self.assertGreaterEqual(q['minimum'],5);self.assertLessEqual(q['maximum'],175)
                self.assertGreater(q['volume'],.01)
    def test_sphere_convergence(self):
        errors=[]
        for h in (.1,.065,.04):
            mesh,_=generate(self.directory,scene(h=h));q=metrics(mesh)
            errors.append((abs(q['volume']/(4*math.pi*.2**3/3)-1),abs(q['area']/(4*math.pi*.2**2)-1)))
        self.assertTrue(np.all(np.array(errors[-1])<np.array(errors[0])*.35),errors)
    def test_hole_and_determinism(self):
        text=scene(model='conductor');a,_=generate(self.directory,text,'a');b,_=generate(self.directory,text,'b')
        self.assertEqual((self.directory/'a.msh').read_bytes(),(self.directory/'b.msh').read_bytes())
        self.assertTrue(np.all(a[1][:,4]==1));self.assertIn(100,a[2].values());conformity(a)
    def test_ground_and_box_planarity(self):
        mesh,_=generate(self.directory,scene(ground=True));conformity(mesh)
        p,c,f=mesh;ground=[face for face,tag in f.items() if tag==30 and np.max(p[list(face),2])<.1]
        self.assertGreater(len(ground),0)
        self.assertTrue(all(np.all(p[list(face),2]==0) for face in ground))
        for face,tag in f.items():
            if tag in (10,11):self.assertTrue(np.all(p[list(face),2]==(-.3 if tag==10 else 1)))
    def test_selection(self):
        from plasmasim.case import resolve
        path=self.directory/'case.toml'
        path.write_text(scene().replace('[mesh]','[mesh]\nmode="gmsh"'));self.assertEqual(resolve(path)['generator_used'],'gmsh')
        path.write_text(scene(ground=True)+'''[[mesh.parts]]
kind='rectangular_pit'
name='pit'
center=[0.2,0.2]
size=[0.1,0.1]
depth=0.1
''');r=resolve(path);self.assertEqual(r['generator_used'],'gmsh');self.assertIn('terrain',r['generator_reason'])
    def test_flat_contact(self):
        for shape,z in (('sphere',.2),('cylinder',.2),('box',.175)):
            for model in ('insulator','conductor'):
                with self.subTest(shape=shape,model=model):
                    mesh,_=generate(self.directory,scene(shape,h=.05,model=model,ground=True,rotation=(0.,0.,0.),z=z))
                    conformity(mesh);self.assertGreaterEqual(metrics(mesh)['minimum'],5)
    def test_multiple_bodies_and_local_sizes(self):
        source=Path(__file__).resolve().parents[1]/'cases/geometry/objects.toml'
        text=source.read_text().split('[[mesh.parts]]\nname = "imported_pyramid"')[0]
        text=text.replace('mode = "gmsh"','mode = "auto"').replace('surface_size = 0.03','surface_size = 0.05').replace('surface_size = 0.02','surface_size = 0.04')
        mesh,resolved=generate(self.directory,text+"\nsurface_model='conductor'\n")
        conformity(mesh,periodic=False);q=metrics(mesh)
        self.assertGreaterEqual(q['minimum'],5);self.assertEqual(resolved['surfaces']['box'],100)
        self.assertIn(100,mesh[2].values());self.assertIn(30,mesh[2].values())

if __name__=='__main__':unittest.main(verbosity=2)
