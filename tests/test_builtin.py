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

def scene(kind='sphere',h=.08,model='insulator',ground=False,rotation=(15.,20.,30.),z=.5,generator="builtin"):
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
generator='{generator}'
center=[0.5,0.5,{z}]
rotation={list(rotation)}
surface_model='{model}'
{SHAPES[kind]}
'''

def generate(directory,text,name='case'):
    path=Path(directory)/f'{name}.toml';path.write_text(text);mesh=path.with_suffix('.msh')
    run=subprocess.run([os.environ['TALUS_CASE_TOOL'],str(path),'--mesh',str(mesh)],capture_output=True,text=True)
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
    p,c,faces=mesh;owners={};walls=(p.min(0),p.max(0))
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
            assert periodic and any(np.all(p[list(f),a]==w[a]) for a in (0,1) for w in walls),'interior crack'
    assert set(faces)<=set(owners),'orphan tagged face'

def shape_value(kind,center,dims,rotation=(0.,0.,0.),scale=(1.,1.,1.)):
    """Implicit function in the gmsh convention: dilate, rotate about x, then y, then z, translate.

    Written independently of src/case_builtin.cpp so orientation, order and scale are checked.
    """
    def about(axis,degrees):
        c,s=math.cos(math.radians(degrees)),math.sin(math.radians(degrees));m=np.eye(3);u,v=(axis+1)%3,(axis+2)%3
        m[u,u]=c;m[u,v]=-s;m[v,u]=s;m[v,v]=c;return m
    rot=about(2,rotation[2])@about(1,rotation[1])@about(0,rotation[0])
    half={'sphere':lambda d:[d,d,d],'ellipsoid':lambda d:d,'box':lambda d:[x/2 for x in d],
          'cylinder':lambda d:[d[0],d[0],d[1]/2]}[kind](dims)
    radii=np.array(half,float)*np.array(scale,float)
    def f(p):
        q=((np.asarray(p)-np.array(center))@rot)/radii
        if kind=='box':return np.abs(q).max(axis=1)-1
        if kind=='cylinder':return np.maximum(np.hypot(q[:,0],q[:,1]),np.abs(q[:,2]))-1
        return np.linalg.norm(q,axis=1)-1
    return f

def periodic_match(points,lo=(0.,0.),hi=(1.,1.)):
    for a in (0,1):
        others=[k for k in range(3) if k!=a]
        low={tuple(p[others]) for p in points if p[a]==lo[a]};high={tuple(p[others]) for p in points if p[a]==hi[a]}
        assert low and low==high,f'periodic faces differ on axis {a}'

class BuiltinTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.directory=Path(self.temp.name)
    def test_shapes_quality_conformity(self):
        for shape in SHAPES:
            with self.subTest(shape=shape):
                mesh,r=generate(self.directory,scene(shape));q=metrics(mesh);conformity(mesh)
                self.assertEqual(r['generator_used'],'builtin');self.assertGreaterEqual(q['minimum'],5);self.assertLessEqual(q['maximum'],175)
                self.assertGreater(q['volume'],.01)
    def test_reduced_robustness_sweep(self):
        # Fixed seeds from the independent review sweep, including free/float/
        # hover/rest, all four shapes, two bodies, and both material models.
        fixtures=json.loads((Path(__file__).parent/'fixtures/builtin_sweep.json').read_text())
        angles=[];fallback=0
        for case in fixtures:
            with self.subTest(seed=case['seed'],modes=case['modes']):
                path=self.directory/f"seed-{case['seed']}.toml";path.write_text(case['toml'])
                r=subprocess.run([os.environ['TALUS_CASE_TOOL'],str(path)],capture_output=True,text=True)
                self.assertEqual(r.returncode,0,r.stderr);resolved=json.loads(r.stdout)
                self.assertEqual(resolved['generator_used'],case['generator'])
                if case['generator']=='gmsh':
                    fallback+=1;self.assertIn(case['reason'],resolved['generator_reason']);continue
                mesh,_=generate(self.directory,case['toml'],f"seed-{case['seed']}")
                q=metrics(mesh);angles.append(q['minimum']);self.assertGreaterEqual(q['minimum'],5)
                self.assertLessEqual(q['maximum'],175);periodic_match(mesh[0])
        self.assertEqual(len(angles)+fallback,30);self.assertGreaterEqual(len(angles),20)
        self.assertGreaterEqual(np.percentile(angles,10),14,angles)
        self.assertGreaterEqual(np.median(angles),16.2,angles)

    def test_growth_cap_is_opt_in(self):
        text=scene(h=.04,model='conductor',rotation=(0.,0.,0.))
        default,_=generate(self.directory,text,'default')
        capped,_=generate(self.directory,text.replace('[mesh]','[mesh]\ngrowth=1.1'),'capped')
        steep,_=generate(self.directory,text.replace('[mesh]','[mesh]\ngrowth=2.0'),'steep')
        self.assertEqual((self.directory/'default.msh').read_bytes(),(self.directory/'steep.msh').read_bytes())
        self.assertGreater(len(capped[1]),1.3*len(default[1]))

    def test_review_multi_body(self):
        text=(Path(__file__).parent/'fixtures/builtin_multi.toml').read_text()
        mesh,resolved=generate(self.directory,text)
        self.assertEqual(resolved['generator_used'],'builtin')
        # The aggregate sweep can conceal one poor multi-body mesh. Preserve
        # the measured improvement at intersecting feature-plane extensions.
        q=metrics(mesh);self.assertGreaterEqual(q['minimum'],12);self.assertLessEqual(q['maximum'],175)
        p,_,faces=mesh
        for tag,kind,center,dims,rotation in ((100,'sphere',[.25,.25,.35],.12,(0.,0.,0.)),
                                           (30,'ellipsoid',[.75,.25,.35],[.13,.08,.11],(20.,35.,10.))):
            ids=sorted({v for f,t in faces.items() if t==tag and np.mean(p[list(f),1])<.5 for v in f})
            self.assertGreater(len(ids),50)
            self.assertLess(np.abs(shape_value(kind,center,dims,rotation)(p[ids])).max(),1e-9)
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
        from talus.case import resolve
        path=self.directory/'case.toml'
        path.write_text(scene(generator='auto').replace('[mesh]','[mesh]\nmode="gmsh"'));self.assertEqual(resolve(path)['generator_used'],'gmsh')
        path.write_text(scene(ground=True,generator='auto')+'''[[mesh.parts]]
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
        mesh,resolved=generate(self.directory,text+"\nsurface_model='conductor'\ngenerator='builtin'\n")
        conformity(mesh,periodic=False);q=metrics(mesh)
        self.assertGreaterEqual(q['minimum'],5);self.assertEqual(resolved['surfaces']['box'],100)
        self.assertIn(100,mesh[2].values());self.assertIn(30,mesh[2].values())

    def test_auto_falls_back_when_builtin_rejects(self):
        from talus.case import resolve
        path=self.directory/'case.toml'
        path.write_text(scene(generator='auto').replace('bulk_size=0.18','bulk_size=0.18\nmax_tets=1000'))
        r=resolve(path);self.assertEqual(r['generator_used'],'gmsh');self.assertIn('max_tets',r['generator_reason'])
        path.write_text(scene(generator='auto').replace('bulk_size=0.18','bulk_size=0.18\nmax_tets=1000').replace("generator='auto'","generator='builtin'"))
        with self.assertRaises(Exception) as caught:resolve(path)
        self.assertIn('max_tets',str(caught.exception))
    def test_gmsh_terrain_keeps_body_surface_size(self):
        from talus.case import mesh as build
        path=self.directory/'case.toml'
        text=scene(ground=True,generator='auto').replace('surface_size=0.08','mode="gmsh"\nsurface_size=0.12').replace("name='body'","name='body'\nsurface_size=0.04")
        path.write_text(text);p,_,faces=read_msh(build(path))
        tri=np.array([f for f,t in faces.items() if t==30]);x=p[tri];centre=x.mean(1)
        on=np.abs(np.linalg.norm(centre-[.5,.5,.5],axis=1)-.2)<.02;self.assertGreater(on.sum(),100)
        edge=np.linalg.norm(x[:,1]-x[:,0],axis=1)
        self.assertLess(float(edge[on].mean()),.06);self.assertGreater(float(edge[~on].mean()),.08)
    def test_orientation_scale_match_gmsh_convention(self):
        cases=[('ellipsoid',[0.22,0.16,0.2],'radii=[0.22,0.16,0.2]',(1.,1.,1.)),
               ('box',[0.4,0.3,0.35],'size=[0.4,0.3,0.35]',(1.,1.,1.)),
               ('cylinder',[0.15,0.4],'radius=0.15\nheight=0.4\nscale=[1.3,0.8,1.0]',(1.3,0.8,1.0))]
        rotation=(15.,20.,30.)
        for kind,dims,keys,scale in cases:
            with self.subTest(kind=kind):
                text=scene(kind,h=.05,rotation=rotation).replace(SHAPES[kind],keys)
                mesh,_=generate(self.directory,text);p,_,faces=mesh
                ids=sorted({v for f,t in faces.items() if t==30 for v in f});self.assertGreater(len(ids),100)
                value=shape_value(kind,[.5,.5,.5],dims,rotation,scale)(p[ids])
                self.assertLess(float(np.abs(value).max()),1e-9,kind)
                periodic_match(p)
    def test_conductor_tags_follow_part_order(self):
        text='''[domain]
box_min=[0.0,0.0,0.0]
box_max=[1.0,1.0,1.0]
periodic_axes=['x','y']
[mesh]
surface_size=0.05
bulk_size=0.12
[[mesh.parts]]
kind='sphere'
name='left'
center=[0.25,0.5,0.5]
radius=0.12
surface_model='conductor'
[[mesh.parts]]
kind='ellipsoid'
name='middle'
center=[0.5,0.5,0.85]
radii=[0.08,0.08,0.06]
[[mesh.parts]]
kind='sphere'
name='right'
center=[0.75,0.5,0.5]
radius=0.12
surface_model='conductor'
'''
        mesh,resolved=generate(self.directory,text);p,_,faces=mesh
        self.assertEqual((resolved['surfaces']['left'],resolved['surfaces']['right'],resolved['surfaces']['middle']),(100,101,30))
        for tag,center in ((100,[.25,.5,.5]),(101,[.75,.5,.5])):
            ids=sorted({v for f,t in faces.items() if t==tag for v in f});self.assertGreater(len(ids),50,tag)
            self.assertLess(float(np.abs(shape_value('sphere',center,.12)(p[ids])).max()),1e-9,tag)
    def test_permittivity_by_part(self):
        # A box resting on the ground: the contact between the two dielectrics
        # has no surface, everything facing the plasma keeps tag 30.
        text=scene('box',h=.08,ground=True,rotation=(0.,0.,0.),z=.175)
        plain,_=generate(self.directory,text,'plain')
        own,resolved=generate(self.directory,text+'epsilon_r=9.0\n','own')
        self.assertEqual(resolved['options']['-material_epsilon'],'9')
        self.assertTrue(np.array_equal(plain[1][:,:4],own[1][:,:4]))
        self.assertEqual(sorted(set(own[1][:,4].tolist())),[1,2,3])
        self.assertTrue(np.array_equal(plain[1][:,4]==1,own[1][:,4]==1))
        self.assertEqual(plain[2],own[2])
        z=own[0][own[1][own[1][:,4]==3][:,:4]][:,:,2]
        self.assertGreater(float(z.min()),-1e-12)
        # Equal values share one tag; the mesh does not depend on the value.
        both=text.replace("name='ground'\n","name='ground'\nepsilon_r=9.0\n")+'epsilon_r=9.0\n'
        shared,resolved=generate(self.directory,both,'shared')
        self.assertEqual(sorted(set(shared[1][:,4].tolist())),[1,3])
        _,other=generate(self.directory,both.replace('9.0','5.0'),'other')
        self.assertEqual(resolved['cache_key'],other['cache_key'])
        for bad in ('epsilon_r=0.0\n',"epsilon_r=2.0\n"):
            path=Path(self.directory)/'bad.toml'
            path.write_text((text if bad.startswith('epsilon_r=0') else text.replace("surface_model='insulator'","surface_model='conductor'"))+bad)
            run=subprocess.run([os.environ['TALUS_CASE_TOOL'],str(path)],capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0);self.assertIn('epsilon_r',run.stderr)
    def test_conductivity_by_part(self):
        # Equal materials share a tag; a part takes from [fields] what it does not set.
        text=scene('box',h=.08,ground=True,rotation=(0.,0.,0.),z=.175)
        plain,_=generate(self.directory,text,'plain')
        both=text.replace("name='ground'\n","name='ground'\nconductivity=0.5\n")+'surface_conductivity=0.25\n'
        own,resolved=generate(self.directory,both,'own');options=resolved['options']
        self.assertEqual((options['-material_epsilon'],options['-material_conductivity'],options['-material_surface_conductivity']),('4,4','0.5,0','0,0.25'))
        self.assertTrue(np.array_equal(plain[1][:,:4],own[1][:,:4]));self.assertEqual(plain[2],own[2])
        self.assertEqual(sorted(set(own[1][:,4].tolist())),[1,3,4])
        _,common=generate(self.directory,both+'[fields]\nepsilon_r=2.0\nconductivity=0.125\n','common')
        self.assertEqual((common['options']['-material_epsilon'],common['options']['-material_conductivity']),('2,2','0.5,0.125'))
        self.assertEqual(resolved['cache_key'],common['cache_key'])
        eps0,e,me=8.8541878128e-12,1.602176634e-19,9.1093837015e-31;length=math.sqrt(eps0*10/(5e6*e));time=math.sqrt(eps0*me/(5e6*e*e))
        si='[normalization]\nnumber_density_cm3=5.0\ntemperature_ev=10.0\n'+both.replace('conductivity=0.5','conductivity_s_m=1.0e-6').replace('surface_conductivity=0.25','surface_conductivity_siemens=1.0e-6')
        _,si=generate(self.directory,si,'si');value=lambda key,i:float(si['options'][key].split(',')[i])
        self.assertAlmostEqual(value('-material_conductivity',0)/(1e-6*time/eps0),1,places=6);self.assertAlmostEqual(value('-material_surface_conductivity',1)/(1e-6*time/(eps0*length)),1,places=6)
        for bad in ("conductivity=-1.0\n","conductivity=1.0\n"):
            path=Path(self.directory)/'bad.toml'
            path.write_text((text if '-' in bad else text.replace("surface_model='insulator'","surface_model='conductor'"))+bad)
            run=subprocess.run([os.environ['TALUS_CASE_TOOL'],str(path)],capture_output=True,text=True)
            self.assertNotEqual(run.returncode,0);self.assertIn('conductivity',run.stderr)
    def test_axis_aligned_features(self):
        for rotation in ((0.,0.,0.),(90.,0.,90.)):
            mesh,_=generate(self.directory,scene('box',h=.065,rotation=rotation))
            q=metrics(mesh);conformity(mesh);periodic_match(mesh[0])
            self.assertAlmostEqual(q['volume'],.4*.3*.35,places=13)
            self.assertAlmostEqual(q['area'],2*(.4*.3+.3*.35+.35*.4),places=13)
            p,_,faces=mesh
            r=np.array([.2,.15,.175]) if rotation==(0.,0.,0.) else np.array([.175,.2,.15])
            for f,t in faces.items():
                if t==30:self.assertTrue(any(np.all(np.abs(p[list(f),a]-.5-s*r[a])<1e-13) for a in range(3) for s in (-1,1)))
            for corner in np.array(np.meshgrid(*[[-x,x] for x in r])).reshape(3,-1).T+.5:
                self.assertLess(np.linalg.norm(p-corner,axis=1).min(),1e-13)
        for thickness in (.03,.05,.07): # thinner than the size: bricks are split until no plane lies inside
            mesh,_=generate(self.directory,scene('box',h=.12,rotation=(0.,0.,0.)).replace('size=[0.4,0.3,0.35]',f'size=[0.4,0.3,{thickness}]'))
            conformity(mesh);self.assertAlmostEqual(metrics(mesh)['volume'],.12*thickness,places=13)
        errors=[]
        for h in (.08,.04,.02):
            mesh,_=generate(self.directory,scene('cylinder',h=h,rotation=(0.,0.,0.)))
            q=metrics(mesh);p,_,faces=mesh
            errors.append([abs(q['volume']/(math.pi*.18**2*.4)-1),abs(q['area']/(2*math.pi*.18*(.18+.4))-1)])
            for f,t in faces.items():
                if t==30:
                    x=p[list(f)];cap=any(np.all(np.abs(x[:,2]-z)<1e-13) for z in (.3,.7))
                    self.assertTrue(cap or np.max(np.abs(np.linalg.norm(x[:,:2]-.5,axis=1)-.18))<1e-12)
        self.assertTrue(np.all(np.array(errors[-1])<.12*np.array(errors[0])),errors)
    def test_rotated_feature_selection(self):
        from talus.case import resolve
        path=self.directory/'case.toml'
        for kind in ('box','cylinder'):
            path.write_text(scene(kind,generator='auto'));r=resolve(path)
            self.assertEqual(r['generator_used'],'gmsh');self.assertIn('sharp edges',r['generator_reason'])
            path.write_text(scene(kind));r=resolve(path)
            self.assertEqual(r['generator_used'],'builtin');self.assertIn('rounded',r['generator_reason'])
            path.write_text(scene(kind,rotation=(.00001,0.,0.),generator='auto'));r=resolve(path)
            self.assertEqual(r['generator_used'],'gmsh')
    def test_horizontal_cylinder_contact(self):
        for rotation in ((90.,0.,0.),(0.,90.,0.)):
            mesh,_=generate(self.directory,scene('cylinder',h=.05,ground=True,rotation=rotation,z=.18))
            p,_,faces=mesh;value=shape_value('cylinder',[.5,.5,.18],[.18,.4],rotation)
            for f,t in faces.items():
                if t==30:
                    x=p[list(f)]
                    self.assertTrue(np.all(x[:,2]==0) or np.abs(value(x)).max()<1e-12)
            conformity(mesh);periodic_match(p)
    def test_refinement_is_local_in_three_dimensions(self):
        text=scene(h=.05,rotation=(0.,0.,0.)).replace("periodic_axes=['x','y']",'').replace('box_max=[1.0,1.0,1.0]','box_max=[3.0,3.0,3.0]').replace('bulk_size=0.18','bulk_size=0.5\ndistance_max=0.4\ngrowth=1.5')
        mesh,_=generate(self.directory,text);p,c,_=mesh;x=p[c[:,:4]];centre=x.mean(1)
        lengths=np.max([np.linalg.norm(x[:,a]-x[:,b],axis=1) for a in range(4) for b in range(a)],axis=0)
        near=np.abs(np.linalg.norm(centre-.5,axis=1)-.2)<.08
        # Same z band as the body, but far away in x/y: tensor-product bands fail.
        far=(centre[:,0]>1.5)&(centre[:,1]>1.5)&(np.abs(centre[:,2]-.5)<.2)
        self.assertGreater(np.median(lengths[far]),3*np.median(lengths[near]))
        self.assertLess(np.median(lengths[near]),.14)
        self.assertLess(len(c),80000)
        conformity(mesh)
    def test_edges_are_finer_than_faces(self):
        """Automatic sizes halve the size along the edges of a box and the rims of a cylinder, and only there."""
        cap=lambda q:np.abs(np.abs(q[:,2])-.2)<1e-9
        for shape,rim,away,faces_of in (('box',lambda q:np.sort(np.abs(np.abs(q)-[.2,.15,.175]),axis=1)[:,1],.1,(lambda q:np.ones(len(q),bool),)),
                                        ('cylinder',lambda q:np.hypot(np.hypot(q[:,0],q[:,1])-.18,np.abs(q[:,2])-.2),.06,(cap,lambda q:~cap(q)))):
            def segments(text):
                """Segments on the edges, then on each kind of face away from them."""
                mesh,resolved=generate(self.directory,text);self.assertEqual(resolved['generator_used'],'builtin');conformity(mesh);self.assertGreaterEqual(metrics(mesh)['minimum'],10)
                p,_,faces=mesh;q=p-.5;sides=np.array(sorted({(min(f[i],f[j]),max(f[i],f[j])) for f,t in faces.items() if t==30 for i,j in ((0,1),(0,2),(1,2))}));distance=rim(q)[sides]
                return [np.count_nonzero(distance.max(1)<1e-9)]+[np.count_nonzero((distance.min(1)>away)&on(q)[sides].all(1)) for on in faces_of],resolved.get('mesh_sizing')
            with self.subTest(shape=shape):
                text=scene(shape,rotation=(0.,0.,0.),generator='auto');written="surface_size=0.08\nbulk_size=0.18\n"
                (edge,*face),sizes=segments(text.replace(written,'sizing="auto"\n'))
                (plain,*plain_face),_=segments(text.replace(written,f"surface_size={sizes['parts'][0]['size']}\nbulk_size={sizes['bulk_size']}\ndistance_max={sizes['distance_max']}\n"))
                self.assertGreater(edge,1.5*plain)
                for fine,coarse in zip(face,plain_face):self.assertGreater(coarse,5);self.assertLess(fine,2*coarse)
    def test_far_field_does_not_follow_a_thin_body(self):
        """A thin plate refines around itself only: its planes do not cut the box into thin slabs."""
        counts=[]
        for height in (.4,.05):
            text=scene('box',h=.05,rotation=(0.,0.,0.)).replace('size=[0.4,0.3,0.35]',f'size=[0.4,0.3,{height}]').replace("periodic_axes=['x','y']",'').replace('box_min=[0.0,0.0,0.0]','box_min=[-1.0,-1.0,-1.0]').replace('box_max=[1.0,1.0,1.0]','box_max=[2.0,2.0,2.0]').replace('bulk_size=0.18','bulk_size=0.4')
            mesh,_=generate(self.directory,text);p,c,_=mesh;x=p[c[:,:4]].mean(1);conformity(mesh,periodic=False)
            counts.append(np.count_nonzero(np.abs(x-.5).max(1)>1.));self.assertGreaterEqual(metrics(mesh)['minimum'],10)
        self.assertLess(counts[1],1.3*counts[0])
    def test_ground_keeps_its_size_around_a_small_body(self):
        """A body on the ground or just above it refines the ground around itself only."""
        def text(z,ground=True):
            s=scene('box',h=.15,ground=True,rotation=(0.,0.,0.),z=z).replace('box_max=[1.0,1.0,1.0]','box_max=[4.0,4.0,2.0]').replace('box_min=[0.0,0.0,-0.3]','box_min=[0.0,0.0,-1.0]').replace('bulk_size=0.18','bulk_size=0.5')
            return s.replace('size=[0.4,0.3,0.35]','size=[0.1,0.1,0.1]\nsurface_size=0.02')
        def far(mesh):
            p,_,faces=mesh;x=p[[f for f,t in faces.items() if t==30]].mean(1);return np.count_nonzero((np.abs(x[:,2])<1e-12)&(np.abs(x[:,:2]-.5).max(1)>1.5))
        # A ball has no planes that could reach across the ground.
        plain,_=generate(self.directory,text(.1).replace("kind='box'","kind='sphere'\nradius=0.05").replace('size=[0.1,0.1,0.1]\n',''))
        for z in (.05,.07,.093):
            with self.subTest(z=z):
                mesh,_=generate(self.directory,text(z));self.assertLess(far(mesh),1.5*far(plain));conformity(mesh);self.assertGreaterEqual(metrics(mesh)['minimum'],10)
    def test_bricks_are_isotropic(self):
        """The bulk size does not divide the box: the bricks stay near cubes, and so do those that a body plane stretches."""
        def angles(text):
            mesh,_=generate(self.directory,text);conformity(mesh);p,c,_=mesh;x=p[c[:,:4]];normals=[]
            for i in range(4):
                a,b,d=(i+1)%4,(i+2)%4,(i+3)%4;n=np.cross(x[:,b]-x[:,a],x[:,d]-x[:,a]);n[np.einsum('ij,ij->i',n,x[:,i]-x[:,a])>0]*=-1
                normals.append(n/np.linalg.norm(n,axis=1)[:,None])
            return np.degrees(np.arccos(np.clip([-np.einsum('ij,ij->i',normals[i],normals[j]) for i in range(4) for j in range(i)],-1,1))).min(0)
        with self.subTest('roots'):
            self.assertGreater(np.median(angles(scene('sphere',h=.05,rotation=(0.,0.,0.)).replace('box_max=[1.0,1.0,1.0]','box_max=[1.0,1.0,0.98]').replace('bulk_size=0.18','bulk_size=0.68'))),55)
        for thickness in (.07,.11,.15):
            with self.subTest('planes',thickness=thickness):
                found=angles(scene('box',h=.05,rotation=(0.,0.,0.)).replace('size=[0.4,0.3,0.35]',f'size=[0.4,0.3,{thickness}]'))
                self.assertGreater(found.min(),28);self.assertGreater(np.median(found),44)
    def test_auto_leaves_room_for_the_cut_tetrahedra(self):
        """A scene whose bricks fit in max_tets but whose mesh does not goes to gmsh instead of stopping."""
        from talus.case import resolve
        text=scene('box',rotation=(0.,0.,0.),generator='auto');count=len(generate(self.directory,text)[0][1]);path=self.directory/'case.toml'
        for factor,generator in ((.95,'gmsh'),(1.7,'builtin')):
            path.write_text(text.replace('bulk_size=0.18\n',f'bulk_size=0.18\nmax_tets={int(factor*count)}\n'));self.assertEqual(resolve(path)['generator_used'],generator)
    def test_auto_tries_doubtful_meshes(self):
        """Automatic selection makes the mesh where the cutting may fail, and takes gmsh if it does."""
        from talus.case import resolve
        def text(low,high,sizes,ground,bodies):
            return f"[domain]\nbox_min=[0.0,0.0,{low}]\nbox_max=[1.0,1.0,{high}]\n[mesh]\n{sizes}"+("[[mesh.parts]]\nkind='ground'\nname='ground'\n" if ground else '')+''.join(
                f"[[mesh.parts]]\nkind='{kind}'\nname='{kind}{i}'\ncenter={list(centre)}\n{shape}\n" for i,(kind,centre,shape) in enumerate(bodies))
        sizes="surface_size={}\nbulk_size={}\n".format;can=lambda height:f'radius=0.1\nheight={height}';block=lambda *size:f'size={list(size)}'
        pair=lambda y,height=.2,z=(.5,.5):[('cylinder',(.5,c,h),can(height)) for c,h in zip((.3,y),z)]
        boxes=lambda x:[('box',(.28,.5,.138),block(.3,.3,.276)),('box',(x,.5,.051),block(.3,.3,.102))]
        cases=(('side by side',text(0.,1.,sizes(.06,.25),False,pair(.57)),text(0.,1.,sizes(.06,.25),False,pair(.72))),
               # The side of a cylinder cuts the coarse bricks along the axis, the sides of a box on the ground those below it.
               ('one above the other',text(0.,1.,sizes(.02,.06),False,pair(.53,.15,(.2,.8))),None),
               ('on the ground',text(-.5,1.,sizes(.025,.06),True,boxes(.62)),text(-.5,1.2,'',True,boxes(.75))),
               # Nothing is close here. Only the trial of every small mesh finds the flat angle.
               ('apart',text(-.1,1.3,'',True,[('sphere',(.3,.45,.21),'radius=0.143'),('box',(.81,.42,.06),block(.28,.06,.12))]),None))
        path=self.directory/'case.toml'
        for name,bad,good in cases:
            for scene_text,generator in ((bad,'gmsh'),(good,'builtin')):
                if scene_text is None:continue
                with self.subTest(name,generator=generator):
                    path.write_text(scene_text);result=resolve(path);self.assertEqual(result['generator_used'],generator,result['generator_reason'])
                    if generator=='builtin':conformity(generate(self.directory,scene_text)[0])
                    else:self.assertRegex(result['generator_reason'],'too close|supports overlap|quality bound')
    def test_planes_that_differ_by_rounding(self):
        """Caps at .38+.05 and .33+.1 are one plane of the grid, and both stay flat."""
        bodies=(('a',(.29,.25,.38),.1),('b',(.71,.71,.33),.2));self.assertNotEqual(.38+.05,.33+.1)
        parts=''.join(f"[[mesh.parts]]\nkind='cylinder'\nname='{n}'\ngenerator='builtin'\ncenter={list(c)}\nradius=0.15\nheight={h}\n" for n,c,h in bodies)
        mesh,_=generate(self.directory,'[domain]\nbox_min=[0.0,0.0,0.0]\nbox_max=[1.0,1.0,1.0]\n[mesh]\nsurface_size=0.08\nbulk_size=0.25\n'+parts);conformity(mesh);p,_,faces=mesh
        q=p[sorted({v for f,t in faces.items() if t==30 for v in f})];off=np.full(len(q),np.inf)
        for _,c,h in bodies:
            r=np.hypot(*(q-c)[:,:2].T);z=np.abs(q[:,2]-c[2])
            off=np.minimum(off,np.where(r<.15+1e-9,np.minimum(np.abs(r-.15),np.abs(z-h/2)),np.inf))
        self.assertLess(off.max(),1e-9)
    def test_bodies_much_smaller_than_the_box(self):
        """The signs at the vertices on a tiny body allow for the rounding of their coordinates."""
        from talus.case import resolve
        for i,c in enumerate(([.3217,.7129,.6173],[.8713,.1371,.4519],[.1129,.5171,.8237])):
            with self.subTest(centre=c):
                path=self.directory/'case.toml'
                path.write_text(scene('box',rotation=(0.,0.,0.),generator='auto').replace("surface_size=0.08\nbulk_size=0.18\n",'').replace('center=[0.5,0.5,0.5]',f'center={c}').replace('size=[0.4,0.3,0.35]','size=[0.00025,0.00025,0.00025]'))
                self.assertEqual(resolve(path)['generator_used'],'builtin')
                mesh,resolved=generate(self.directory,path.read_text());q=metrics(mesh);conformity(mesh)
                self.assertAlmostEqual(q['volume']/.00025**3,1,places=6);self.assertGreaterEqual(q['minimum'],10)
                self.assertNotIn('edge_size',resolved['scene']['mesh']['parts'][0]);self.assertIn('edge_size',resolved['mesh_sizing']['parts'][0])
    def test_ground_stays_planar_at_contact(self):
        for shape,z,dims in (('sphere',.2,.2),('cylinder',.2,[.18,.4]),('box',.175,[.4,.3,.35])):
            for model in ('insulator','conductor'):
                with self.subTest(shape=shape,model=model):
                    mesh,_=generate(self.directory,scene(shape,h=.05,model=model,ground=True,rotation=(0.,0.,0.),z=z))
                    p,_,faces=mesh;f=shape_value(shape,[.5,.5,z],dims)
                    for face,tag in faces.items():
                        if tag not in (30,100):continue
                        x=p[list(face)]
                        self.assertTrue(np.all(x[:,2]==0) or np.abs(f(x)).max()<1e-9,(shape,model,x.tolist()))
                    periodic_match(p)

if __name__=='__main__':unittest.main(verbosity=2)
