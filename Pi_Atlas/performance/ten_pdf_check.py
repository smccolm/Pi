"""Verify every ranked record in the typeset PDFs and render pages for review."""
from collections import Counter
import json
from pathlib import Path
import re
import sys
import unicodedata
import pymupdf as fitz
from PIL import Image,ImageDraw

root=Path(__file__).resolve().parents[1]
out=root/'performance/ten_second_results'
review=root.parent/'.work'/'ten-pdf-review'
review.mkdir(parents=True,exist_ok=True)
rows=json.loads((out/'browser_results.json').read_bytes())['rows']
expected={r['id'] for r in rows}
order=[r['id'] for r in rows]
score_ranks=Counter(r['rank'] for r in rows)
assert len(order)==len(expected)
assert rows==sorted(rows,key=lambda r:(-r['best_digits'],-r['median_digits'],r['id']))
entries={e['id']:e for e in json.loads((root/'catalogue.json').read_bytes())['entries']}
raw_records=(root/'docs/Pi_Atlas_Ranked_LaTeX.txt').read_text(encoding='utf8').splitlines()
assert raw_records==[line for i,r in enumerate(rows,1) for line in
                     [f"{i}. {r['id']} {r['name']}",entries[r['id']]['latex'],'']][:-1]
pdf_dir=Path(sys.argv[1]) if len(sys.argv)>1 else root/'docs'
for label in ['Pi_Atlas_Ten_Second_Report','Pi_Atlas_Ten_Second_Atlas']:
    tex=(root/'docs'/(label+'.tex')).read_text(encoding='utf8')
    blocks={ident:block for ident,block in re.findall(
        r'\\hypertarget\{formula:(PI-[A-Z]{3}-\d{3})\}(.*?)\\end\{minipage\}',tex,re.S)}
    assert list(blocks)==order
    for r in rows:
        ident=r['id']
        literal=entries[ident]['latex']
        assert (r'\formula{'+literal+'}' in blocks[ident] or
                '% Catalogue LaTeX: '+literal+'\n'+r'\formula{' in blocks[ident]),ident
        assert r'\hyperlink{formula:'+ident+'}' in tex,ident
    pdf_path=pdf_dir/(label+'.pdf')
    if len(sys.argv)==1:
        alternate=pdf_path.with_stem(pdf_path.stem+'_Ranked')
        if alternate.exists() and alternate.stat().st_mtime_ns>pdf_path.stat().st_mtime_ns:
            pdf_path=alternate
    pdf=fitz.open(pdf_path)
    texts=[p.get_text() for p in pdf]
    targets=pdf.resolve_names()
    positions=sorted(order,key=lambda ident:(targets['formula:'+ident]['page'],-targets['formula:'+ident]['to'][1]))
    assert positions==order and targets['formula:'+order[0]]['page']==0
    toc=pdf.get_toc()
    bookmarks=[title for level,title,_ in toc if re.match(r'\d+\. PI-',title)]
    assert bookmarks==[f"{i}. {r['id']} {r['name']}" for i,r in enumerate(rows,1)]
    rank_start=next(i for i,t in enumerate(texts) if 'Select a formula ID' in t)
    trial_start=next(p-1 for _,title,p in toc if title.endswith('Individual trial scores'))
    family_start=next(p-1 for _,title,p in toc if title.endswith('Family index'))
    assert targets['formula:'+order[-1]]['page']<family_start<rank_start<trial_start
    assert all(fam in texts[family_start] for fam in {r['family'] for r in rows})
    links={link.get('nameddest') for i in range(rank_start,trial_start) for link in pdf[i].get_links()}
    assert all('formula:'+ident in links for ident in order)
    for i,r in enumerate(rows,1):
        ident=r['id']
        page=targets['formula:'+ident]['page']
        title=f'{i}. {ident}'
        record=texts[page].split(title,1)[1]
        record=re.split(r'\n\d+\. PI-[A-Z]{3}-\d{3}',record,maxsplit=1)[0]
        rendered,raw_and_stats=record.split('Raw LaTeX\n',1)
        assert len(rendered.splitlines())>2,(label,ident,'missing display')
        assert (f"Tied score rank {r['rank']}" in rendered)==(score_ranks[r['rank']]>1)
        raw,stats=raw_and_stats.split('Correct digits in 10 s\n',1)
        assert raw.replace('\n','')==entries[ident]['latex'],(label,ident,'raw PDF text')
        mean=sum(t['correct_digits'] for t in r['trials'])/sum(t['wall_seconds'] for t in r['trials'])
        expected_stats=['Mean digits/s','Measured steps','Estimated steps',f"{r['best_digits']:,}",
                        f'{mean:,.2f}',f"{r['measured_steps']:,}",f"{r['estimated_steps']:,}"]
        assert stats.splitlines()[:7]==expected_stats,(ident,stats[:130])
        assert f"Scoring trial {r['winning_trial']} of 10" in stats,ident
        assert r['implementation'] in ' '.join(unicodedata.normalize('NFKC',stats).split()),(ident,'algorithm')
    # Check that the PDF stores the original one-line string for copy-aware readers.
    tagged=[]
    for pg in pdf:
        for hextext in re.findall(rb'/ActualText\s*<FEFF([a-fA-F0-9]+)>',pg.read_contents()):
            tagged.append(bytes.fromhex(hextext.decode()).decode('utf-16be'))
    assert tagged==[entries[ident]['latex'] for ident in order]
    full='\n'.join(texts)
    assert expected<=set(re.findall(r'PI-[A-Z]{3}-\d{3}',full))
    assert f"{rows[0]['best_digits']:,}" in full and f"{len(rows)*10:,}" in full
    assert '??' not in full and not re.search(r'one.second (?:study|benchmark|trial|winner)|previous (?:benchmark|run|ranking)|speedups?',full,re.I)
    # Inspect the generated text for clipped margins on every page.
    for i,page in enumerate(pdf):
        bad=[w for w in page.get_text('words',flags=fitz.TEXTFLAGS_WORDS|fitz.TEXT_IGNORE_ACTUALTEXT)
             if w[0]<6 or w[2]>page.rect.width-6]
        if bad:raise ValueError((label,i+1,bad[:2]))
    indices=sorted(set([0,1,2,3,family_start,rank_start,trial_start,len(pdf)//2,len(pdf)-1]+[
        targets['formula:'+ident]['page'] for ident in
        ('PI-ARC-006','PI-HYP-063','PI-BIN-023','PI-DIG-006','PI-CMP-002',order[-1])]))
    for i in indices:
        pix=pdf[i].get_pixmap(matrix=fitz.Matrix(1.15,1.15),alpha=False)
        pix.save(str(review/f'{label}-{i+1}.png'))
    for page0 in range(0,len(pdf),20):
        subset=range(page0,min(page0+20,len(pdf)))
        sheet=Image.new('RGB',(5*205,((len(subset)+4)//5)*280),'#e0e2e2')
        draw=ImageDraw.Draw(sheet)
        for j,i in enumerate(subset):
            pix=pdf[i].get_pixmap(matrix=fitz.Matrix(.32,.32),alpha=False)
            im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
            x,y=(j%5)*205,(j//5)*280
            sheet.paste(im,(x+3,y+3));draw.text((x+4,y+258),str(i+1),fill='black')
        sheet.save(review/f'{label}-sheet-{page0//20+1}.jpg')
    print(label,len(pdf),'pages;',len(rows),'ranked equations, raw strings, bookmarks, scores and step counts verified.')
    pdf.close()

