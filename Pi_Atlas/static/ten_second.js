'use strict';
const get = id => document.getElementById(id);
const fmt = value => value == null ? '—' : value.toLocaleString('en-US');
let data, chosen = location.hash.slice(1);

function details(r) {
  get('detail-pane').hidden = !r;
  if (!r) return;
  chosen = r.id;
  get('name').textContent = r.id + ' · ' + r.name;
  get('method').textContent = r.implementation + ' · ' + r.workers + ' requested CPU worker(s).';
  get('steps').textContent = 'Measured ' + fmt(r.measured_steps) + ' steps at the best checkpoint. ' +
    (r.estimated_steps == null ? '' : 'Convergence estimate ' + fmt(r.estimated_steps) + ' steps. ') + r.step_definition + '.';
  get('inner').textContent = r.inner_work && r.inner_work !== r.step_definition ? r.inner_work : '';
  get('source').href = '/#' + r.id;
  get('trials').replaceChildren();
  for (const t of r.trials) {
    const tr = get('trials').insertRow();
    for (const value of [t.trial,fmt(t.correct_digits),fmt(t.measured_steps),t.last_report_ms?.toFixed(3) ?? '—'])
      tr.insertCell().textContent = value;
    const td = tr.insertCell();
    if (t.certificate_sha256) {
      const a = document.createElement('a');
      a.href = '/ten-certificates/' + t.certificate_sha256 + '.bin';
      a.download = t.certificate_sha256 + '.bin';
      a.textContent = 'Binary';
      td.append(a);
    }
  }
  document.querySelectorAll('#ranking button').forEach(b => b.setAttribute('aria-current',String(b.dataset.id === chosen)));
}

function render() {
  if (!data) return;
  const query = get('query').value.trim().toLowerCase();
  const metric = get('sort').value;
  const rows = data.rows.filter(r => (r.id + ' ' + r.name).toLowerCase().includes(query));
  rows.sort((a,b) => b[metric]-a[metric] || b.median_digits-a.median_digits || a.id.localeCompare(b.id));
  get('ranking').replaceChildren();
  for (const r of rows) {
    const tr = get('ranking').insertRow();
    const td = tr.insertCell();
    const button = document.createElement('button');
    button.textContent = r.id;
    button.dataset.id = r.id;
    button.onclick = () => details(r);
    const name = document.createElement('small');
    name.textContent = r.name;
    td.append(button,name);
    for (const value of [r.best_digits,r.median_digits,r.best_digits_per_second,r.trials.length])
      tr.insertCell().textContent = fmt(value);
  }
  details(rows.find(r => r.id === chosen) || rows[0]);
}

async function refresh() {
  try {
    const response = await fetch('/api/ten-second', {cache:'no-store'});
    if (!response.ok) throw Error('The results service is unavailable.');
    data = await response.json();
    const env = data.environment;
    get('host').textContent = [env.cpu,env.gpu?.name,env.platform].filter(Boolean).join(' · ');
    const done = data.rows.filter(r => r.trials.length === 10).length;
    get('status').textContent = (data.complete ? 'Verified final results. ' : 'Study in progress. Provisional scores. ') +
      fmt(data.trial_count) + ' of ' + fmt(data.total*10) + ' trials saved. ' + done + ' of ' + data.total + ' formulas complete.';
    get('downloads').hidden = !data.complete;
    render();
  } catch (err) {
    get('status').textContent = err.message;
  }
  if (!data?.complete) setTimeout(refresh,30000);
}
get('query').oninput = get('sort').onchange = render;
window.addEventListener('hashchange', () => {chosen=location.hash.slice(1);get('query').value='';render();});
refresh();

