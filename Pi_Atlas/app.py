"""Local browser application and CLI. Python 3.10+; dependencies are bundled."""
import argparse
import csv
from datetime import datetime,timezone
from http.server import ThreadingHTTPServer,SimpleHTTPRequestHandler
import io
import json
from pathlib import Path
import secrets
import threading
import time
import webbrowser
from engine import *

JOBS={}
LOCK=threading.Lock()

def execute_job(job,payload):
    try:
        mode=payload.get('mode','single');ids=payload.get('ids',['PI-HYP-018'])
        if not isinstance(ids,list) or not 1<=len(ids)<=len(ENTRIES) or any(i not in ENTRIES for i in ids):raise ValueError('Select valid formula IDs')
        ids=list(dict.fromkeys(ids));steps=int(payload.get('steps',6));dps=int(payload.get('dps',150));digits=int(payload.get('digits',100));budget=float(payload.get('budget',5));workers=int(payload.get('workers',2))
        if not 0.1<=budget<=30 or not 1<=workers<=8:raise ValueError('Budget 0.1..30 seconds; workers 1..8')
        params=payload.get('params') or {};backend=payload.get('backend','recurrence')
        if mode=='single':
            job['total']=1;job['message']='Computing and independently verifying'
            job['rows'].append(run_one(ids[0],steps,dps,params,backend,workers,budget))
        elif mode=='compare':
            if not 1<=steps<=30:raise ValueError('Comparison steps: 1..30')
            job['total']=len(ids)*steps
            for ident in ids:
                for n in range(1,steps+1):
                    if job['cancel']:break
                    job['message']=f'{ident}, step {n}'
                    precision=recommended_precision(ident,n) if payload.get('auto_precision',True) else dps
                    try:job['rows'].append(run_one(ident,n,precision,seconds=budget))
                    except BudgetExceeded:job['rows'].append(dict(id=ident,steps=n,status='budget reached'))
                if job['cancel']:break
        elif mode=='benchmark':
            job['total']=len(ids)
            for ident in ids:
                if job['cancel']:break
                job['message']=f'Targeting {digits} matching digits: {ident}'
                selected_backend=backend if ident=='PI-HYP-018' else 'recurrence'
                job['rows'].append(target_run(ident,digits,selected_backend,workers,seconds=budget,repeats=3))
        elif mode=='hex':
            job['total']=1;job['message']='Extracting hexadecimal digits and checking an independent enclosure'
            job['rows'].append(bbp_hex(int(payload.get('position',0)),int(payload.get('count',12))))
        else:raise ValueError('Unknown mode')
        job['status']='cancelled' if job['cancel'] else 'complete'
        job['message']='Finished' if not job['cancel'] else 'Stopped between computations'
    except Exception as e:
        job['status']='error';job['message']=f'{type(e).__name__}: {e}'
    finally:
        job['elapsed']=time.perf_counter()-job['started']

class Handler(SimpleHTTPRequestHandler):
    def __init__(self,*args,**kwargs):super().__init__(*args,directory=str(ROOT/'static'),**kwargs)
    def log_message(self,*args):pass
    def json_response(self,data,status=200):
        raw=json.dumps(data,ensure_ascii=False).encode();self.send_response(status);self.send_header('Content-Type','application/json; charset=utf-8');self.send_header('Content-Length',str(len(raw)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(raw)
    def do_GET(self):
        local=ROOT/'performance'/'cutoff_results'
        ten=ROOT/'performance'/'ten_second_results'
        if self.path=='/api/ten-second':
            from ten_live import snapshot
            self.json_response(snapshot(ROOT,ENTRIES));return
        downloads={
            '/ten-second.csv': (ten/'Ten_Second_Rankings.csv','text/csv'),
            '/ten-second-trials.csv': (ten/'Ten_Second_Trials.csv','text/csv'),
            '/ten-second.json': (ten/'all_results.json','application/json'),
            '/ten-second-report.pdf': (ROOT/'docs'/'Pi_Atlas_Ten_Second_Report.pdf','application/pdf'),
            '/api/one-second': (local/'browser_results.json','application/json'),
            '/one-second.csv': (local/'One_Second_Results.csv','text/csv'),
            '/one-second-trials.csv': (local/'One_Second_Trials.csv','text/csv'),
            '/one-second.json': (local/'all_results.json','application/json'),
            '/one-second-report.pdf': (ROOT/'docs'/'Pi_Atlas_One_Second_Report.pdf','application/pdf'),
        }
        if self.path.startswith('/ten-certificates/'):
            name=self.path.removeprefix('/ten-certificates/')
            digest=name.removesuffix('.bin')
            if name==digest+'.bin' and len(digest)==64 and all(c in '0123456789abcdef' for c in digest):
                downloads[self.path]=(ten/'certificates'/name,'application/octet-stream')
        if self.path.startswith('/certificates/'):
            filename=self.path.removeprefix('/certificates/')
            ident=filename.removesuffix('.json')
            if filename==ident+'.json' and ident in ENTRIES:
                downloads[self.path]=(local/filename,'application/json')
        if self.path in downloads:
            path, mime=downloads[self.path]
            if self.path=='/ten-second-report.pdf' and (ROOT/'static/ranked-formulas.pdf').is_file():
                path=ROOT/'static/ranked-formulas.pdf'
            if not path.is_file():
                self.send_error(404, 'Measurement output unavailable');return
            self.send_response(200);self.send_header('Content-Type',mime)
            self.send_header('Content-Length',str(path.stat().st_size));self.end_headers()
            with path.open('rb') as source:
                import shutil
                shutil.copyfileobj(source,self.wfile)
            return
        if self.path=='/api/catalogue':self.json_response(CATALOGUE)
        elif self.path=='/api/environment':self.json_response(environment())
        elif self.path.startswith('/api/job/'):
            key=self.path.rsplit('/',1)[-1];job=JOBS.get(key)
            if not job:self.json_response({'error':'Unknown job'},404);return
            view={k:v for k,v in job.items() if k not in ['started','cancel']};view['elapsed']=time.perf_counter()-job['started'] if job['status']=='running' else job['elapsed'];self.json_response(view)
        elif self.path=='/api/samples':
            p=ROOT/'results'/'sample_profiles.json';self.json_response(json.loads(p.read_bytes()) if p.exists() else {'rows':[]})
        elif self.path=='/report.pdf':
            p=ROOT/'docs'/'Pi_Atlas_Report.pdf'
            if not p.exists():self.send_error(404);return
            self.send_response(200);self.send_header('Content-Type','application/pdf');self.end_headers();self.wfile.write(p.read_bytes())
        else:super().do_GET()
    def do_POST(self):
        # Local server, no CORS, reject cross-site POSTs and excessive request bodies.
        origin=self.headers.get('Origin','');host=self.headers.get('Host','')
        if origin and origin not in ['http://'+host,'https://'+host]:self.json_response({'error':'Same-origin request required'},403);return
        try:
            size=int(self.headers.get('Content-Length','0'))
            if size>100000:raise ValueError('Request too large')
            payload=json.loads(self.rfile.read(size))
            if self.path=='/api/cancel':
                job=JOBS.get(payload.get('job'))
                if job:job['cancel']=True
                self.json_response({'status':'cancellation requested'});return
            if self.path!='/api/start':self.send_error(404);return
            with LOCK:
                if any(j['status']=='running' for j in JOBS.values()):self.json_response({'error':'A calculation is already running'},409);return
                key=secrets.token_hex(8);job=dict(id=key,status='running',message='Starting',rows=[],total=1,started=time.perf_counter(),cancel=False,mode=payload.get('mode','single'),environment=environment());JOBS[key]=job
                # Keep recent results, without deleting the active one.
                while len(JOBS)>20:del JOBS[next(iter(JOBS))]
            threading.Thread(target=execute_job,args=(job,payload),daemon=True).start();self.json_response({'job':key})
        except Exception as e:self.json_response({'error':str(e)},400)

def main():
    p=argparse.ArgumentParser(description='Pi Atlas: runnable catalogue and convergence lab')
    sub=p.add_subparsers(dest='command')
    serve=sub.add_parser('serve');serve.add_argument('--port',type=int,default=8765);serve.add_argument('--no-browser',action='store_true')
    one=sub.add_parser('run');one.add_argument('id');one.add_argument('--steps',type=int,default=5);one.add_argument('--dps',type=int,default=150);one.add_argument('--backend',choices=['recurrence','binary','parallel'],default='recurrence');one.add_argument('--workers',type=int,default=2);one.add_argument('--depth',type=int);one.add_argument('--offset',type=int);one.add_argument('--lambda',dest='lam',type=float)
    bench=sub.add_parser('benchmark');bench.add_argument('--digits',type=int,default=100);bench.add_argument('--budget',type=float,default=3);bench.add_argument('--ids',nargs='*',default=list(ENTRIES));bench.add_argument('--output',default='results/local_benchmark.json')
    hx=sub.add_parser('hex');hx.add_argument('--position',type=int,default=1000);hx.add_argument('--count',type=int,default=12)
    args=p.parse_args()
    if args.command in [None,'serve']:
        port=getattr(args,'port',8765);server=ThreadingHTTPServer(('127.0.0.1',port),Handler);url=f'http://127.0.0.1:{port}'
        print('Pi Atlas is running at '+url+'\nPress Ctrl+C to stop.',flush=True)
        if not getattr(args,'no_browser',False):webbrowser.open(url)
        try:server.serve_forever()
        except KeyboardInterrupt:server.server_close()
    elif args.command=='run':
        params={k:v for k,v in [('depth',args.depth),('offset',args.offset),('lambda',args.lam)] if v is not None}
        print(json.dumps(run_one(args.id,args.steps,args.dps,params,args.backend,args.workers),indent=2))
    elif args.command=='benchmark':
        rows=[]
        for ident in args.ids:
            r=target_run(ident,args.digits,seconds=args.budget);rows.append(r);print(ident,r['status'],flush=True)
        path=Path(args.output);path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps({'environment':environment(),'rows':rows},indent=2));print(path.resolve())
    elif args.command=='hex':print(json.dumps(bbp_hex(args.position,args.count),indent=2))

if __name__=='__main__':main()
