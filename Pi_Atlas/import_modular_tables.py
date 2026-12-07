"""Audit and normalize CCY Tables 5–11. Optional authoring: lxml and SymPy.
Input is an archived source HTML, not downloaded during application startup.
The full source is not distributed; normalized mathematical data is retained.
"""
from pathlib import Path
from lxml import html
import sympy as s
import json,re,hashlib
from sympy.parsing.sympy_parser import parse_expr,standard_transformations,implicit_multiplication_application
ROOT=Path(__file__).resolve().parent
TRANS=standard_transformations+(implicit_multiplication_application,)

def parse_math(el):
    tag=el.tag.split('}')[-1]
    children=[c for c in el if c.tag not in ['annotation','annotation-xml']]
    if tag in ['math','semantics']:return parse_math(children[0])
    if tag=='mn':return el.text
    if tag=='mo':return {'−':'-','⋅':'*','×':'*','⁢':'*','​':'*','⁡':'','=':'='}.get(el.text,el.text)
    if tag=='mfrac':return '('+parse_math(children[0])+')/('+parse_math(children[1])+')'
    if tag=='msup':return '('+parse_math(children[0])+')**('+parse_math(children[1])+')'
    if tag=='msqrt':return 'sqrt('+''.join(parse_math(c) for c in children)+')'
    if tag in ['mrow','mstyle','mpadded']:return ''.join(parse_math(c) for c in children)
    if tag=='mspace':return ''
    raise ValueError('Unsupported MathML '+tag)

def value(cell):
    node=cell.xpath('.//math')[0]
    st=parse_math(node).split('=')[0]
    return parse_expr(st,transformations=TRANS),node.get('alttext')

def main():
    source=ROOT/'research'/'ccy.html';doc=html.fromstring(source.read_bytes());out=[]
    for table in range(5,12):
        level={5:1,6:1,7:2,8:2,9:3,10:3,11:4}[table]
        for tr in doc.get_element_by_id(f'S11.T{table}').xpath('.//tr')[1:]:
            cells=tr.xpath('./td|./th')
            if len(cells)!=5:continue
            raw=' '.join(cells[0].xpath('./text()')).strip()
            try:
                if cells[0].xpath('.//math'):nu,nu_tex=value(cells[0])
                else:nu=s.Rational(re.match(r'[\d/]+',raw).group())
            except Exception:continue
            if not cells[3].xpath('.//math'):
                out.append(dict(table=table,level=level,nu=str(nu),status='excluded: undefined coefficient'));continue
            try:
                X,xtex=value(cells[2]);lam,ltex=value(cells[3]);mu={1:1728,2:256,3:108,4:64}[level]
                correction={}
                if table==6 and nu==13:
                    correction=dict(html_lambda_value=s.sstr(lam),transcription_note='HTML renders sqrt(1) followed by 3. The original PDF, page 44, Table 6, gives sqrt(13); the PDF was visually checked.',pdf_source='https://arxiv.org/pdf/2602.09352',pdf_page=44)
                    lam=(1339+125*s.sqrt(13))/(2**2*3**2*13*43)
                z=mu*X
                q=float(s.N(z,25))
                if abs(q)>1+1e-12:
                    status='excluded: ordinary series diverges'
                elif q>=1-1e-12:status='excluded: nonconvergent boundary'
                else:status='candidate'
                ell=level if q>0 else 4*level//__import__('math').gcd(4,level)
                K=s.sqrt(s.Rational(ell)/nu)/(2*s.sqrt(1-z))
                out.append(dict(table=table,level=level,nu=str(nu),X=s.sstr(X),lambda_value=s.sstr(lam),z=s.sstr(z),K=s.sstr(K),source_X_latex=xtex,source_lambda_latex=ltex,source_references=cells[4].text_content().strip(),ratio=q,status=status,**correction))
            except Exception as e:out.append(dict(table=table,level=level,nu=str(nu),status='parse failure',detail=str(e)))
    obj=dict(source='https://arxiv.org/html/2602.09352v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),rows=out)
    (ROOT/'modular_table_data.json').write_text(json.dumps(obj,indent=2))
    from collections import Counter
    print(len(out),Counter(r['status'] for r in out))
if __name__=='__main__':main()
