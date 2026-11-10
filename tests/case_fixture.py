"""Keep historical geometry kernel fixtures independent of the public case reader."""
from pathlib import Path
try:
    import tomllib
except ImportError:
    import tomli as tomllib


def install_kernel_fixture_reader(kind):
    import importlib
    module=importlib.import_module('plasmasim.meshing.make_'+kind)
    public=module.read_scene
    def reader(path):
        raw=tomllib.loads(Path(path).read_text())
        if 'objects' in raw or 'features' in raw or 'ground' in raw or 'lambda_D_m' in raw or any(k in raw.get('domain',{}) for k in ('min','max','x','y')):
            return module._normalize_scene(path,raw)
        return public(path)
    module.read_scene=reader
