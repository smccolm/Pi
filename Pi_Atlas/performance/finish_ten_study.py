"""Wait on the actual Windows study process, then audit and publish the completed dataset."""
import argparse
import ctypes
import json
import os
from pathlib import Path
import subprocess
import sys
import time

def main():
    args=argparse.ArgumentParser()
    args.add_argument('--pid',type=int,required=True)
    args.add_argument('--tex',required=True)
    args.add_argument('--pdf-python',required=True)
    a=args.parse_args()
    here=Path(__file__).resolve().parent
    total=len(json.loads((here.parent/'catalogue.json').read_bytes())['entries'])
    k=ctypes.WinDLL('kernel32',use_last_error=True)
    k.OpenProcess.argtypes=[ctypes.c_ulong,ctypes.c_int,ctypes.c_ulong]
    k.OpenProcess.restype=ctypes.c_void_p
    k.WaitForSingleObject.argtypes=[ctypes.c_void_p,ctypes.c_ulong]
    k.WaitForSingleObject.restype=ctypes.c_ulong
    k.CloseHandle.argtypes=[ctypes.c_void_p]
    k.SetThreadExecutionState.argtypes=[ctypes.c_ulong]
    k.SetThreadExecutionState.restype=ctypes.c_ulong
    # Temporary system-required request while the study is active. The display may sleep.
    k.SetThreadExecutionState(0x80000001)
    try:
        handle=k.OpenProcess(0x00100000,0,a.pid)
        if handle:
            try:
                while True:
                    status=k.WaitForSingleObject(handle,45000)
                    if status==0:break
                    if status!=258:raise ctypes.WinError(ctypes.get_last_error())
            finally:k.CloseHandle(handle)
        if len(list((here/'ten_second_results').glob('PI-*.json')))!=total:
            # The durable trial files make a single transient controller restart safe.
            print('Controller exited before the dataset was complete. Resuming saved windows.',flush=True)
            subprocess.run([sys.executable,'-X','utf8','-u',str(here/'ten_study.py')],cwd=here.parent,check=True)
        subprocess.run([sys.executable,'-X','utf8','-u',str(here/'ten_publish.py'),
                        '--pdf-python',a.pdf_python,'--tex',a.tex],cwd=here.parent,check=True)
    finally:
        k.SetThreadExecutionState(0x80000000)


if __name__=='__main__':
    main()

