"""Build campbell.dll against the project's FLINT DLL with Visual Studio x64."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import native


def build():
    native.self_check()
    compiler=shutil.which('cl')
    if compiler is None:
        locate=Path(os.environ['ProgramFiles(x86)'])/'Microsoft Visual Studio/Installer/vswhere.exe'
        compiler=subprocess.check_output([locate,'-latest','-products','*','-find',
            'VC/Tools/MSVC/**/bin/Hostx64/x64/cl.exe'],text=True).strip().splitlines()[0]
    tools=Path(compiler).parent
    src=HERE/'campbell.c'
    names=re.findall(r'^IMPORT [\w *]+?(\w+)\(',src.read_text(),re.M)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        folder=Path(tmp)
        (folder/'flint.def').write_text(f'LIBRARY {Path(native.lib._name).name}\nEXPORTS\n'+'\n'.join(names))
        subprocess.run([tools/'lib.exe','/nologo','/machine:x64','/def:flint.def','/out:flint.lib'],cwd=folder,check=True)
        subprocess.run([compiler,'/nologo','/O2','/GS-','/c',str(src)],cwd=folder,check=True)
        subprocess.run([tools/'link.exe','/nologo','/dll','/noentry','/nodefaultlib','/out:campbell.dll',
                        'campbell.obj','flint.lib'],cwd=folder,check=True)
        os.replace(folder/'campbell.dll',HERE/'campbell.dll')


if __name__=='__main__':
    build()
