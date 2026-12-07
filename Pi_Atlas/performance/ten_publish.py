"""Finish the audited ten-second dataset, compile both reports and publish the atlas."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED

import ten_audit
import ten_tables
from refined_report import MASTER,build_master
from ten_report import DOC,RAW_SOURCE,write_reports
from ten_study import OUT,HERE,read,save,utc
import fast_engine as fast


def place(src,dest):
    tmp=dest.with_name(dest.name+'.publishing')
    shutil.copy2(src,tmp)
    os.replace(tmp,dest)


def publish_pdf(src,dest):
    try:
        place(src,dest)
    except PermissionError as err:
        if err.winerror not in (5,32) or not dest.exists():
            raise
        # PDF viewers on Windows can hold an open copy with sharing disabled.
        alternate=dest.with_stem(dest.stem+'_Ranked')
        os.replace(dest.with_name(dest.name+'.publishing'),alternate)
        print(f'Open PDF retained at {dest}. Ranked edition saved to {alternate}.',flush=True)
        return alternate
    return dest


def require_exports(rows):
    trials_by_id={r['id']:r for r in rows}
    with (OUT/'Ten_Second_Trials.csv').open(encoding='utf-8-sig',newline='') as f:
        actual=list(csv.DictReader(f))
    assert len(actual)==10*len(rows)
    for r in actual:
        original=trials_by_id[r['id']]['trials'][int(r['trial'])-1]
        assert int(r['correct_digits'])==original['correct_digits']
        assert float(r['wall_seconds'])==10 and float(r['digits_per_second'])==original['correct_digits']/10
        assert r['measured_steps']==('' if original['measured_steps'] is None else str(original['measured_steps']))
        assert int(r['estimated_steps'])==original['estimated_steps']
    with (OUT/'Ten_Second_Rankings.csv').open(encoding='utf-8-sig',newline='') as f:
        assert [r['id'] for r in csv.DictReader(f)]==[r['id'] for r in rows]


def inventory(dest):
    fields=['id','name','family','step','asymptotic_digits_per_step','status','locator','source_urls','latex','parallelism','relation']
    tmp=dest.with_suffix('.tmp')
    with tmp.open('w',newline='',encoding='utf-8-sig') as f:
        out=csv.DictWriter(f,fieldnames=fields)
        out.writeheader()
        for e in fast.ENTRIES.values():
            row={k:e.get(k,'') for k in fields}
            row['source_urls']=' | '.join(fast.CAT['sources'][s]['url'] for s in e['sources'] if fast.CAT['sources'][s]['url'])
            out.writerow(row)
    tmp.replace(dest)


def publish_full_atlas(stage):
    workspace=HERE.parent.parent
    for ext in ('.pdf','.tex'):
        master=DOC/(MASTER+ext)
        backup=DOC/('Pi_Atlas_Desktop_Atlas'+ext)
        if not backup.exists():
            shutil.copy2(master,backup)
        promote=publish_pdf if ext=='.pdf' else place
        promoted=promote(stage/master.name,master)
        if ext=='.pdf':
            master_pdf=promoted
        if (workspace/(MASTER+'.tex')).exists():
            promote(stage/master.name,workspace/master.name)
    sources=DOC/'Pi_Atlas_LaTeX_Source.zip'
    zip_tmp=sources.with_suffix('.tmp')
    members=[MASTER+'.tex','Pi_Atlas_Ten_Second_Report.tex','Pi_Atlas_Ten_Second_Atlas.tex',
             RAW_SOURCE,'ten_second_figures/leaders.pdf','ten_second_figures/family_rates.pdf']
    with ZipFile(zip_tmp,'w',compression=ZIP_DEFLATED) as archive:
        for member in members:
            archive.write(DOC/member,member)
    os.replace(zip_tmp,sources)
    return master_pdf,sources


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--pdf-python',required=True,help='Python with PyMuPDF and Pillow for extract/render checks')
    ap.add_argument('--tex',default='tectonic')
    ap.add_argument('--render-audited',action='store_true',help='Typeset the existing audited result exports')
    arg=ap.parse_args()
    if arg.render_audited:
        data=read(OUT/'browser_results.json')
        env,audit,rows=data['environment'],data['audit'],data['rows']
        assert audit==read(OUT/'audit.json') and audit['scored_trials']==len(rows)*10
        assert {r['id'] for r in rows}==set(fast.ENTRIES)
        for r in rows:
            raw=read(OUT/(r['id']+'.json'))
            assert [(t['correct_digits'],t['certificate_sha256'],t['measured_steps']) for t in r['trials']]==[
                (t['matching_digits'],t.get('certificate_sha256'),t.get('steps')) for t in raw['runs']]
        measured=read(OUT/'all_results.json')
        assert measured['audit']==audit and measured['environment']==env
        rows,_=ten_tables.build(measured['rows'],env,audit)
    else:
        measured,env,audit=ten_audit.audit()
        print('Decimal-text audit complete:',audit['scored_trials'],'scored windows',flush=True)
        rows,_=ten_tables.build(measured,env,audit)
    require_exports(rows)
    write_reports(rows,env,audit)
    names=['Pi_Atlas_Ten_Second_Report','Pi_Atlas_Ten_Second_Atlas']
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        stage=Path(temp)
        for name in names:
            with (OUT/(name+'-tex.log')).open('wb') as log:
                subprocess.run([arg.tex,name+'.tex','--outdir',str(stage)],cwd=DOC,stdout=log,stderr=subprocess.STDOUT,check=True)
        subprocess.run([arg.pdf_python,'-X','utf8',str(HERE/'ten_pdf_check.py'),str(stage)],cwd=HERE.parent,check=True)
        build_master(stage,arg.tex)
        published_pdfs=[publish_pdf(stage/(name+'.pdf'),DOC/(name+'.pdf')) for name in names]
        master_pdf,sources=publish_full_atlas(stage)
    web=HERE.parent/'static'
    place(published_pdfs[0],web/'ranked-formulas.pdf')
    place(DOC/RAW_SOURCE,web/RAW_SOURCE)
    workspace=HERE.parent.parent
    local_inventory=HERE.parent/'Pi_Atlas_Inventory.csv'
    inventory(local_inventory)
    if (workspace/'Pi_Atlas_Inventory.csv').exists():
        place(local_inventory,workspace/local_inventory.name)
    files=[OUT/'Ten_Second_Rankings.csv',OUT/'Ten_Second_Trials.csv',master_pdf,*published_pdfs,DOC/RAW_SOURCE,sources]
    save(OUT/'published.json',dict(entries=len(rows),trials=len(rows)*10,finished_utc=utc(),
                                  output_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}))
    print('Study published:',master_pdf,flush=True)


if __name__=='__main__':
    main()

