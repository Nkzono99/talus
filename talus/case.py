"""One case schema, resolved by the same C++ reader used by the MPI binary."""
from __future__ import annotations
import re
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
try:
    import tomllib
except ImportError:
    import tomli as tomllib

DATA = Path(__file__).with_name('data')

def _helper(binary=None):
    executable=binary or os.environ.get('TALUS_CASE_TOOL') or shutil.which('talus-case')
    if not executable:
        root=Path(__file__).resolve().parents[1]
        executable=str(root/'build/talus-case') if (root/'build/talus-case').is_file() else None
    if not executable: raise RuntimeError('talus-case が必要です。ビルド後 PATH または TALUS_CASE_TOOL を設定してください。')
    return str(executable)

def resolve(path, binary=None):
    path=Path(path).resolve()
    executable=_helper(binary)
    proc=subprocess.run([str(executable),str(path)],text=True,capture_output=True)
    if proc.returncode: raise ValueError(proc.stderr.strip())
    return json.loads(proc.stdout)

def schema_check(path):
    import jsonschema
    config=tomllib.loads(Path(path).read_text())
    try:
        jsonschema.Draft202012Validator(json.loads((DATA/'talus.schema.json').read_text())).validate(config)
    except jsonschema.ValidationError as exc:
        raise ValueError('Schema: '+'.'.join(map(str,exc.absolute_path))+': '+exc.message) from exc
    return config

def legacy_scene(path, terrain):
    """Internal adapter to the existing OCC kernels, never an alternate input schema."""
    result=resolve(path);s=result['scene'];d=s['domain'];m=dict(s['mesh']);parts=m.pop('parts',[])
    sizes={k:v for k,v in m.items() if k in ('mode','surface_size','bulk_size','distance_min','distance_max','z_grading','fine_height','growth','solid_growth','dx','min_sicn','max_tets')}
    lo=d.get('box_min',[0.,0.,-1. if terrain else 0.]);hi=d.get('box_max',[1.,1.,2. if terrain else 1.])
    if terrain:
        ground=next(p for p in parts if p['kind']=='ground')
        model=ground.get('surface_model','insulator')
        g={'kind':'dielectric' if model=='insulator' else 'hole','eps_r':float(ground.get('epsilon_r',result['options'].get('-epsilon',1)))}
        if 'volume_tag' in ground:g['volume_tag']=ground['volume_tag']
        if model!='insulator':g['boundary_tag']=result['surfaces'][ground['name']]
        else:g['bottom_tag']=result['surfaces'][m.get('boundaries',{}).get('bottom','bottom')]
        features=[];bodies=[]
        for p in parts:
            if p['kind']=='ground':continue
            if p['kind'] in ('sphere','ellipsoid','cylinder','box'):
                o={k:v for k,v in p.items() if k not in ('kind','generator','surface_model','material','epsilon_r','center','rotation')}
                o.update(shape=p['kind'],position=p['center'],rotation_deg=p.get('rotation',[0,0,0]))
                if p.get('surface_model','insulator')!='insulator':o.update(surface_model=p['surface_model'],boundary_tag=result['surfaces'][p['name']])
                bodies.append(o)
                continue
            f={k:v for k,v in p.items() if k not in ('kind','generator','surface_model','material','epsilon_r')}
            f['shape']=p['kind']
            if 'rotation' in f:f['rotation_deg']=f.pop('rotation')
            if p.get('surface_model','insulator')!='insulator':
                f.update(material='hole',boundary_tag=result['surfaces'][p['name']])
            features.append(f)
        sizes['mode']=result['mesh_mode']
        raw={'domain':{'x':lo[:1]+hi[:1],'y':[lo[1],hi[1]],'z_bottom':lo[2],'z_top':hi[2],
                       'periodic':[a in d.get('periodic_axes',[]) for a in ('x','y')],'top_tag':result['surfaces'][m.get('boundaries',{}).get('top','top')]},
             'ground':g,'mesh':sizes,'features':features}
        if bodies:raw['bodies']=bodies
    else:
        objects=[]
        for p in parts:
            o={k:v for k,v in p.items() if k not in ('kind','generator','surface_model','material','epsilon_r','center','rotation')}
            o.update(shape=p['kind'],position=p.get('center',[0,0,0]),rotation_deg=p.get('rotation',[0,0,0]))
            if p.get('surface_model','insulator')!='insulator':o.update(surface_model=p['surface_model'],boundary_tag=result['surfaces'][p['name']])
            objects.append(o)
        raw={'domain':{'min':lo,'max':hi,'boundary':d.get('boundary','electrodes')},'mesh':{k:v for k,v in sizes.items() if k in ('surface_size','bulk_size','distance_min','distance_max')},'objects':objects}
    return raw,result

def mesh(path,binary=None):
    path=Path(path).resolve();result=resolve(path,binary)
    if result['options'].get('-mesh'):return Path(result['options']['-mesh'])
    cache=path.parent/result['scene']['mesh'].get('cache','.talus-mesh-cache')
    output=cache/(result['cache_key']+'.msh')
    if output.exists():return output
    cache.mkdir(parents=True,exist_ok=True)
    if result['mesh_mode'] in ('kuhn','builtin'):
        tool=_helper(binary)
        proc=subprocess.run([tool,str(path),'--mesh',str(output)],capture_output=True,text=True)
        if proc.returncode:raise ValueError(proc.stderr)
    elif result['mesh_mode']=='gmsh':
        from .meshing import make_terrain,make_geometry
        terrain=any(p['kind']=='ground' for p in result['scene']['mesh'].get('parts',[]))
        (make_terrain if terrain else make_geometry).generate(path,output,quiet=True)
    else:raise ValueError('slab is generated inside talus; no cache prebuild is needed')
    return output

def estimates(result):
    s=result['scene'];m=s['mesh'];d=s['domain'];lo=d.get('box_min',[0,0,0]);hi=d.get('box_max',[1,1,1])
    volume=1.
    for a,b in zip(lo,hi):volume*=b-a
    h=m.get('dx',m.get('surface_size',.1));cells=max(6,int(6*volume/h**3))
    particles=0.
    opts=result['options'];count=int(opts.get('-nspecies',2))
    for i in range(count):
        weight=float(opts.get(f'-species_{i}_weight',0));density=float(opts.get(f'-species_{i}_density',opts.get('-density',1)))
        particles+=density*volume/weight if weight else cells*int(opts.get(f'-species_{i}_ppc',opts.get('-ppc',8)))
    memory=cells*1700+particles*160
    state=cells*200+particles*120
    steps=int(opts.get('-steps',20));every=int(opts.get('-output_every',0));checkpoint=int(opts.get('-checkpoint_every',0))
    frames=len({steps}|set(range(every,steps+1,every) if every else [])|set(range(checkpoint,steps+1,checkpoint) if checkpoint else []))
    return dict(tets_upper_estimate=cells,particles_upper_estimate=int(particles),memory_bytes_estimate=int(memory),output_bytes_estimate=int(state*frames),note='上限寄りの概算。地形・grading・流入/放出・solver fill-in で変化する。')

def main(argv):
    parser=argparse.ArgumentParser(prog='talusx');sub=parser.add_subparsers(dest='command',required=True)
    config=sub.add_parser('config');cs=config.add_subparsers(dest='action',required=True);init=cs.add_parser('init');init.add_argument('path',nargs='?',default='case.toml');init.add_argument('--force',action='store_true')
    describe=sub.add_parser('describe');describe.add_argument('key')
    for name in ('lint','inspect','mesh'):
        p=sub.add_parser(name);p.add_argument('path');p.add_argument('--binary');p.add_argument('--json',action='store_true')
    args=parser.parse_args(argv)
    if getattr(args,'binary',None):os.environ['TALUS_CASE_TOOL']=args.binary
    try:
        if args.command=='config':
            path=Path(args.path)
            with path.open('w' if args.force else 'x') as out:out.write((DATA/'template.toml').read_text())
            print(path);return 0
        if args.command=='describe':
            rows=json.loads((DATA/'options.json').read_text())
            # Accept keys as written in a case file: no <i>/<name>/<tag> placeholders, no array indices.
            plain=lambda text:re.sub(r'\.(<[a-z]+>|\d+)(?=\.|$)','',text)
            query=plain(args.key);matches=[r for r in rows if any(query in plain(r[k]) for k in ('key','physical','option','section'))]
            if not matches and '.' in query:
                # A user-chosen surface/material name sits in the path: fall back to the final key.
                last=query.rsplit('.',1)[1];matches=[r for r in rows if any(x.endswith('.'+last) for k in ('key','physical') for x in plain(r[k]).split(','))]
            if not matches:raise ValueError('Unknown key: '+args.key)
            for row in matches:print(f"{row['key']} {row['physical']} ({row['option']})\n  {row['description']}\n  type={row['type']} default={row['default']} unit={row['unit']} modes={row['modes']}")
            return 0
        if args.command=='mesh':print(mesh(args.path,args.binary));return 0
        path=Path(args.path)
        if args.command=='inspect' and path.is_dir():
            print(json.dumps(tomllib.loads((path/'case.resolved.toml').read_text()),indent=2,ensure_ascii=False));return 0
        schema_check(path);result=resolve(path,args.binary)
        # Gmsh-specific geometry contracts also run during lint without meshing.
        if result['mesh_mode']=='gmsh':
            from .meshing import make_terrain,make_geometry
            terrain=any(p['kind']=='ground' for p in result['scene']['mesh'].get('parts',[]))
            (make_terrain if terrain else make_geometry).read_scene(path)
        result['estimates']=estimates(result)
        result['values']={}
        for option,value in result['options'].items():
            row={'normalized':value,'source':result['sources'].get(option,'case')}
            for spec in json.loads((DATA/'options.json').read_text()):
                pattern=re.escape(spec['option']).replace('<i>',r'\d+').replace('<tag>',r'\d+')
                if re.fullmatch(pattern,option):
                    row['unit']=spec['unit']
                    if spec['unit'] in result['scales'] and spec['type'] in ('real','vector','reals'):
                        row['physical']=[float(v)*result['scales'][spec['unit']] for v in value.split(',')]
                    break
            result['values'][option]=row
        if args.command=='inspect' or args.json:print(json.dumps(result,indent=2,ensure_ascii=False))
        else:print('status=ok checks=toml,schema,preflight\n'+json.dumps(result['estimates'],ensure_ascii=False))
        return 0
    except (ValueError,OSError,RuntimeError,ImportError,KeyError) as exc:parser.exit(2,f'talusx: {exc}\n')
