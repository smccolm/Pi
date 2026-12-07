"""Atlas QPC controller with raw post-deadline dyadic retention for Windows large precision."""
import multiprocessing as mp
import threading
import time
from cutoff import HEADER, cpu_time


def timed(ident,plan,mode,budget_ns,worker,retain):
    parent,child=mp.get_context('spawn').Pipe()
    proc=mp.get_context('spawn').Process(target=worker,args=(child,ident,plan,mode,None))
    proc.start();child.close();timer=None
    try:
        if not parent.poll(60):raise TimeoutError('Worker initialization timed out')
        ready=parent.recv_bytes()
        if ready.startswith(b'ERROR '):raise RuntimeError(ready.decode())
        import pickle
        state,pid=pickle.loads(ready)
        if state!='ready':raise RuntimeError('Worker not ready')
        baseline=cpu_time(proc.sentinel)
        start=time.perf_counter_ns()+25_000_000
        deadline=start+budget_ns;kill={}
        def stop():
            time.sleep(max(0,(deadline-time.perf_counter_ns())/1e9-.00030))
            while time.perf_counter_ns()<deadline:pass
            kill['requested_ns']=time.perf_counter_ns()
            proc.terminate()
        timer=threading.Thread(target=stop);timer.start()
        parent.send(start)
        records=[];last=None;late=0;failure=None
        while True:
            try:packet=parent.recv_bytes()
            except (OSError,EOFError):break
            received=time.perf_counter_ns()
            if received>deadline:
                late+=1;continue
            if packet.startswith(b'ERROR '):
                failure=packet.decode();break
            n,d,w,e=HEADER.unpack_from(packet)
            if len(packet)==HEADER.size:raise RuntimeError('Empty checkpoint')
            records.append(dict(received_ns=received-start,steps=n,working_dps=d,work=w,
                                bytes=len(packet)-HEADER.size))
            last=packet
        timer.join();proc.join()
        physical=time.perf_counter_ns()
        cpu=cpu_time(proc.sentinel)-baseline
        if failure:raise RuntimeError(failure)
        if proc.exitcode not in (-15,65536,1):
            raise RuntimeError('Unexpected worker exit code '+str(proc.exitcode))
        row=dict(id=ident,backend=plan['backend'],implementation=plan['implementation'],workers=plan['workers'],
                 strategy=mode,budget_ns=budget_ns,window_start_qpc_ns=start,deadline_qpc_ns=deadline,
                 pid=pid,kill_requested_ns=kill['requested_ns']-start,joined_ns=physical-start,
                 observed_exit_code=proc.exitcode,cpu_seconds=cpu,average_cpu_cores=cpu/(budget_ns/1e9),
                 rejected_late_messages=late,checkpoint_count=len(records),checkpoints=records)
        if last is None:
            return dict(row,status='no checkpoint',matching_digits=0,last_report_ns=None)
        n,d,w,e=HEADER.unpack_from(last)
        row.update(status='published',steps=n,working_dps=d,work=w,last_report_ns=records[-1]['received_ns'])
        row.update(retain(e,memoryview(last)[HEADER.size:]))
        return row
    finally:
        if timer and timer.is_alive():timer.join()
        if proc.is_alive():proc.terminate()
        proc.join();parent.close();proc.close()
