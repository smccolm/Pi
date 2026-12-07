'use strict';
const byId = id => document.getElementById(id);
const fmt = n => n.toLocaleString('en-US');
let rows = [], selected;
function cells(row, values) {
  for (const value of values) row.insertCell().textContent = value;
}
function drawProfile(points) {
  const box = byId('profile');
  box.replaceChildren();
  const svgNS = 'http://www.w3.org/2000/svg';
  const svg = document.createElementNS(svgNS, 'svg');
  svg.setAttribute('viewBox','0 0 436 120'); svg.setAttribute('role','img');
  svg.setAttribute('aria-label','Verified prefix by formula step. Linear digit scale. Values are listed below.');
  const max = Math.max(1, ...points.map(p => p.matching_digits));
  const x = i => 22 + 392*i / Math.max(1, points.length-1);
  const y = p => 96 - 78*p.matching_digits/max;
  function shape(name, attrs) {
    const e = document.createElementNS(svgNS, name);
    for(const [a,v] of Object.entries(attrs)) e.setAttribute(a,v);
    svg.append(e);return e;
  }
  shape('line',{x1:20,y1:96,x2:415,y2:96,stroke:'#bbc9c6'});
  points.forEach((p,i) => {
    if(i && !p.precision_capped && !points[i-1].precision_capped)
      shape('line',{x1:x(i-1),y1:y(points[i-1]),x2:x(i),y2:y(p),stroke:'#087c75','stroke-width':2});
    shape('circle',{cx:x(i),cy:y(p),r:4,stroke:'#087c75',fill:p.precision_capped?'white':'#087c75'});
    shape('text',{x:x(i),y:115,'text-anchor':'middle','font-size':11}).textContent=p.steps;
  });
  box.append(svg);
  const wrap = document.createElement('div'); wrap.className='table-wrap';
  const table = document.createElement('table');
  cells(table.insertRow(), ['Step',...points.map(p=>p.steps)]);
  cells(table.insertRow(), ['Digits',...points.map(p=>fmt(p.matching_digits)+(p.precision_capped?'+':''))]);
  wrap.append(table);box.append(wrap);
  if(points.some(p=>p.precision_capped)) box.append('A + marks the verification limit for that finite-step sample.');
}
function show(row) {
  selected = row.id;
  byId('name').textContent = row.id+' · '+row.name;
  const precision=row.backend==='native'?fmt(row.working_dps)+' requested decimal digits':'binary64 arithmetic';
  byId('config').textContent = row.implementation+' · '+row.strategy_label+'. Best trial, '+fmt(row.steps)+' steps, '+precision+' and '+row.workers+' requested CPU worker(s).';
  byId('step').textContent = row.step;
  byId('parameters').textContent = row.parameter_note || '';
  drawProfile(row.profile);
  byId('trials').replaceChildren();
  row.trials.forEach((r,i)=>cells(byId('trials').insertRow(),[i+1,r.last_report_ms===null?'None':r.last_report_ms.toFixed(3),fmt(r.matching_digits),r.checkpoint_count,r.average_cpu_cores.toFixed(2)]));
  byId('range').textContent = 'Each cutoff was 1,000 ms. Score range '+fmt(row.minimum_digits)+'–'+fmt(row.maximum_digits)+' digits. Median observed CPU use '+row.median_cpu_cores.toFixed(2)+' cores.';
  byId('formula-link').href='/#'+row.id;
  byId('certificate-link').href='/certificates/'+row.id+'.json';
  document.querySelectorAll('#ranking button').forEach(b=>b.setAttribute('aria-current',String(b.dataset.id===selected)));
}
function render() {
  const query=byId('query').value.trim().toLowerCase(), family=byId('families').value;
  const visible=rows.filter(r=>(!family || r.family===family) && (r.id+' '+r.name).toLowerCase().includes(query));
  const order={digits:(a,b)=>b.maximum_digits-a.maximum_digits||b.median_digits-a.median_digits,median:(a,b)=>b.median_digits-a.median_digits,cores:(a,b)=>b.median_cpu_cores-a.median_cpu_cores,reports:(a,b)=>b.best_checkpoint_count-a.best_checkpoint_count,id:()=>0};
  visible.sort((a,b)=>order[byId('sort').value](a,b)||a.id.localeCompare(b.id));
  const table=byId('ranking');table.replaceChildren();
  for(const r of visible) {
    const tr=table.insertRow(), td=tr.insertCell(), button=document.createElement('button'), small=document.createElement('small');
    button.textContent=r.id;button.dataset.id=r.id;button.onclick=()=>show(r);small.textContent=r.name;td.append(button,small);
    cells(tr,[fmt(r.maximum_digits),fmt(r.median_digits),fmt(r.minimum_digits)]);
  }
  byId('count').textContent=visible.length+' of '+rows.length+' entries';
  byId('detail-pane').hidden=!visible.length;
  if(visible.length) show(visible.find(r=>r.id===selected)||visible[0]);
}
async function init() {
  const resp=await fetch('/api/one-second');if(!resp.ok)throw Error('No completed measurement dataset is available.');
  const data=await resp.json(), e=data.environment;rows=data.rows;
  byId('host').textContent=e.cpu+' · '+e.gpu.name+' · '+(e.ram_bytes/2**30).toFixed(1)+' GiB usable RAM · '+e.platform;
  for(const family of [...new Set(rows.map(r=>r.family))].sort())byId('families').add(new Option(family,family));
  function openLinkedFormula() {
    const linked = rows.find(row => row.id === location.hash.slice(1));
    if (linked) {
      selected = linked.id;
      byId('query').value = '';
      byId('families').value = '';
    }
    render();
  }
  byId('query').oninput=render;byId('families').onchange=byId('sort').onchange=render;
  window.addEventListener('hashchange', openLinkedFormula);
  openLinkedFormula();
}
init().catch(e=>byId('host').textContent=e.message);
