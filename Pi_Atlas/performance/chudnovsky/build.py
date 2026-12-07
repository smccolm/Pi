"""Build the dedicated Windows x64 FLINT kernel with the installed MSVC toolset."""
from pathlib import Path
import os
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
    dll=Path(native.lib._name)
    compiler=shutil.which("cl")
    if not compiler:
        vswhere=Path(os.environ["ProgramFiles(x86)"])/"Microsoft Visual Studio/Installer/vswhere.exe"
        candidates=subprocess.check_output([vswhere,"-latest","-products","*","-find",
            "VC/Tools/MSVC/**/bin/Hostx64/x64/cl.exe"],text=True).splitlines()
        if not candidates:
            raise RuntimeError("The x64 MSVC compiler is required.")
        compiler=candidates[0]
    toolset=Path(compiler).parent
    src=HERE/"chudnovsky.c"
    exports=re.findall(r"^IMPORT [\w *]+?(\w+)\(",src.read_text(),re.M)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        root=Path(tmp)
        (root/"flint.def").write_text(f"LIBRARY {dll.name}\nEXPORTS\n"+"\n".join(exports))
        subprocess.run([toolset/"lib.exe","/nologo","/machine:x64","/def:flint.def","/out:flint.lib"],cwd=root,check=True)
        subprocess.run([compiler,"/nologo","/O2","/GS-","/c",str(src)],cwd=root,check=True)
        subprocess.run([toolset/"link.exe","/nologo","/dll","/noentry","/nodefaultlib","/out:chudnovsky.dll",
                        "chudnovsky.obj","flint.lib"],cwd=root,check=True)
        os.replace(root/"chudnovsky.dll",HERE/"chudnovsky.dll")


if __name__=="__main__":
    build()
