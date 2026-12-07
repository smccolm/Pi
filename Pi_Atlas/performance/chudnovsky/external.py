"""Measure the author's Windows Zen 4 y-cruncher build with the Atlas cutoff."""
import argparse
import ctypes as C
from ctypes import wintypes as W
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

from experiment import HERE,IDENT,save,verify
import cutoff
from flint import arb,ctx
from ten_verify import encode


def contain_children():
    """Closing the worker's last job handle at cutoff also kills its current solver."""
    class Limits(C.Structure):
        _fields_=[('process_time',C.c_int64),('job_time',C.c_int64),('flags',W.DWORD),
                  ('min_ws',C.c_size_t),('max_ws',C.c_size_t),('processes',W.DWORD),
                  ('affinity',C.c_size_t),('priority',W.DWORD),('scheduling',W.DWORD)]
    class Extended(C.Structure):
        _fields_=[('basic',Limits),('io_counters',C.c_uint64*6),('memory_limits',C.c_size_t*4)]
    win=C.WinDLL('kernel32',use_last_error=True)
    win.CreateJobObjectW.argtypes=[C.c_void_p,W.LPCWSTR]
    win.CreateJobObjectW.restype=W.HANDLE
    win.SetInformationJobObject.argtypes=[W.HANDLE,C.c_int,C.c_void_p,W.DWORD]
    win.AssignProcessToJobObject.argtypes=[W.HANDLE,W.HANDLE]
    win.CloseHandle.argtypes=[W.HANDLE]
    job=win.CreateJobObjectW(None,None)
    if not job:
        raise C.WinError(C.get_last_error())
    limits=Extended()
    limits.basic.flags=0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    if not (win.SetInformationJobObject(job,9,C.byref(limits),C.sizeof(limits))
            and win.AssignProcessToJobObject(job,W.HANDLE(-1))):
        code=C.get_last_error()
        win.CloseHandle(job)
        raise C.WinError(code)
    return job  # Kept open for the worker lifetime. The handle is non-inheritable.


def checkpoints(ident,plan,mode):
    if ident!=IDENT:
        raise ValueError(ident)
    job=contain_children()
    n=0
    index=0
    while job:
        n=plan['hex_digits'][index] if index<len(plan['hex_digits']) else n+plan['stride']
        stage=Path(plan['scratch'])/str(index)
        stage.mkdir()
        command=[plan['exe'],'pause:0','skip-warnings','custom','pi','-algorithm:0',f'-hex:{n}',
                 '-o',str(stage),'-od:1','-compress:0','-verify:0','-mode:ram']
        result=subprocess.run(command,cwd=stage,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW,check=True)
        log=result.stdout
        (Path(plan['logs'])/f'{index}.txt').write_bytes(log)
        terms=re.search(rb'Series CommonP2B3\.\.\.\s*([\d,]+) terms',log)
        if not terms or not re.search(rb'Algorithm:\s+Chudnovsky \(1988\)',log):
            raise ValueError('Missing Chudnovsky formula or term count in solver output')
        steps=int(terms[1].replace(b',',b''))
        with (stage/'Pi - Hex - Chudnovsky.txt').open('rb') as f:
            if f.read(2)!=b'3.':
                raise ValueError('Invalid hexadecimal integer part')
            digits=f.read()
        if len(digits)!=n:
            raise ValueError('Incomplete hexadecimal output')
        mantissa=(3<<(4*n))+int(digits,16)
        del digits
        with ctx.workprec(4*n+8):
            exact=arb((mantissa,-4*n))
        yield exact,steps,math.ceil(n*math.log10(16)),n
        index+=1


def run(out,exe,schedule,stride,repeats,calibrate):
    out.mkdir(exist_ok=True,parents=True)
    certs=out/'certificates'
    certs.mkdir(exist_ok=True)
    plan=dict(exe=str(exe.resolve()),hex_digits=schedule,stride=stride,workers=32,backend='native',
              implementation='y-cruncher Zen 4 Chudnovsky (1988), hexadecimal output')
    cfg=dict(plan=plan,repeats=repeats,calibration=calibrate,budget_ns=10_000_000_000,
             solver_sha256=hashlib.sha256(exe.read_bytes()).hexdigest())
    path=out/'configuration.json'
    if path.exists() and json.loads(path.read_bytes())!=cfg:
        raise ValueError('Choose a fresh folder for new settings')
    save(path,cfg)
    def retain(value,requested):
        raw=encode(value)
        key=hashlib.sha256(raw).hexdigest()
        dest=certs/(key+'.bin')
        if not dest.exists():
            dest.write_bytes(raw)
        return dict(certificate_sha256=key)
    for index in range(1,repeats+1):
        dest=out/f'{index:02d}-ycruncher.json'
        if dest.exists():
            continue
        logs=out/f'logs-{index:02d}'
        logs.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out) as scratch:
            settings=dict(plan,scratch=str(Path(scratch).resolve()),logs=str(logs.resolve()))
            trial=cutoff.timed(IDENT,settings,'fresh-targets',cfg['budget_ns'],checkpoint_fn=checkpoints,verifier=retain)
        assert trial['observed_exit_code']==-15
        assert trial['deadline_qpc_ns']-trial['window_start_qpc_ns']==cfg['budget_ns']
        assert all(c['received_ns']<=cfg['budget_ns'] for c in trial['checkpoints'])
        # The controller measures the Python worker's CPU time, excluding its solver subprocess.
        trial.pop('cpu_seconds')
        trial.pop('average_cpu_cores')
        save(dest,trial)
        print(index,trial.get('work'), 'hex digits received;',trial.get('last_report_ns'),'ns',flush=True)
    if not calibrate:
        ctx.threads=plan['workers']
        verify(out)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--exe',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--hex',nargs='+',type=int,required=True)
    ap.add_argument('--stride',type=int,default=100_000_000)
    ap.add_argument('--repeats',type=int,default=10)
    ap.add_argument('--calibrate',action='store_true',help='Save timing and certificates for a pilot without scoring it')
    args=ap.parse_args()
    run(args.out,args.exe,args.hex,args.stride,args.repeats,args.calibrate)
