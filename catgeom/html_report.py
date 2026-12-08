"""Zero-CDN interactive 6-Layer Catalytic Geometry HTML Dashboard (EN / 日本語 switchable)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def render_catgeom_html(cases: list[dict[str, Any]], standalone: bool = True) -> str:
    data_json = json.dumps(cases, ensure_ascii=False).replace("</", r"<\/")
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>catgeom — 6-Layer Catalytic Geometry Interactive Dashboard</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1140px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:18px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:18px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-bottom:16px}}
  .card{{background:#fff;border:1px solid #cbd5e1;border-radius:10px;padding:14px 16px}}
  .lbl{{font-size:11.5px;color:#64748b;font-weight:700;margin-bottom:4px}}
  .val{{font-size:18px;font-weight:700;font-family:"SF Mono",Menlo,Consolas,monospace}}
  .panel{{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:18px;margin-bottom:16px}}
  .pill-ok{{display:inline-block;padding:2px 8px;border-radius:999px;background:#dcfce7;color:#166534;font-size:11.5px;font-weight:700}}
  .pill-no{{display:inline-block;padding:2px 8px;border-radius:999px;background:#fee2e2;color:#991b1b;font-size:11.5px;font-weight:700}}
  pre{{background:#0f172a;color:#e2e8f0;padding:14px;border-radius:8px;overflow-x:auto;font-family:"SF Mono",Menlo,Consolas,monospace;font-size:12px}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="catgeom — 6-Layer Catalytic Geometry Evaluator Dashboard" data-ja="catgeom — 6層触媒幾何構造・反応配座評価ダッシュボード">catgeom — 6-Layer Catalytic Geometry Evaluator Dashboard</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="Interactive NAC threshold sensitivity slider &amp; 3D CIP stereochemistry inspector (CLI: catgeom ... --html)" data-ja="NAC距離閾値スライダー＆3D CIP立体化学インスペクタ（CLI: catgeom ... --html 対応）">Interactive NAC threshold sensitivity slider &amp; 3D CIP stereochemistry inspector (CLI: catgeom ... --html)</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <div id="case-tabs" style="display:flex;gap:6px"></div>
      <a class="btn" href="https://github.com/polyketide/catgeom" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>

  <div class="grid" id="cards"></div>

  <div class="panel" id="nac-panel">
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:12px;margin-bottom:12px">
      <div style="font-weight:700" data-en="Interactive NAC Distance Cutoff Sensitivity Sweep" data-ja="インタラクティブ NAC（近攻撃配座）距離閾値感度スイープ">Interactive NAC Distance Cutoff Sensitivity Sweep</div>
      <div style="font-family:monospace;font-size:13px">
        <span data-en="Cutoff d_max:" data-ja="距離閾値 d_max:">Cutoff d_max:</span>
        <b id="cut-lbl">3.60 Å</b>
        <input type="range" id="cut-sl" min="3.00" max="4.50" step="0.05" value="3.60" oninput="render()">
      </div>
    </div>
    <div id="nac-rows" style="font-family:monospace;font-size:13px;line-height:1.8"></div>
  </div>

  <div class="panel">
    <div style="font-weight:700;margin-bottom:8px" data-en="Full Structured Evaluation JSON" data-ja="構造化評価出力 JSON 全文">Full Structured Evaluation JSON</div>
    <pre id="raw-json"></pre>
  </div>
</div>

<script>
const CASES = {data_json};
let IDX = 0, LANG = 'en';

function setL(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  renderTabs(); render();
}}
function renderTabs(){{
  if(CASES.length<=1){{ document.getElementById('case-tabs').innerHTML=''; return; }}
  document.getElementById('case-tabs').innerHTML = CASES.map((c,i)=>
    `<button class="btn ${{i===IDX?'act':''}}" onclick="IDX=${{i}};renderTabs();render()">${{LANG==='en'?c.label_en:c.label_ja}}</button>`
  ).join('');
}}
function render(){{
  const R = CASES[IDX].report;
  const cut = parseFloat(document.getElementById('cut-sl').value);
  document.getElementById('cut-lbl').textContent = cut.toFixed(2)+' Å';

  const rmsd = R.rmsd && R.rmsd.ok ? R.rmsd.rmsd_A.toFixed(2)+' Å' : 'N/A';
  const st = R.stereo && R.stereo.ok ? (R.stereo.centres.length ? R.stereo.centres.map(c=>'atom'+c.atom_idx+':'+c.label).join(', ') : (LANG==='en'?'achiral (0 centres)':'アキラル (0中心)')) : 'N/A';
  const metRows = (R.metal && R.metal.rows) || [];
  const metTxt = metRows.length ? metRows.map(m=>`${{m.ref}}: J=${{m.jaccard}}`).join(' · ') : 'N/A';
  const cov = R.covalent_intra || R.covalent_inter;
  const covTxt = cov && cov.ok ? `${{cov.n_bonded}}/${{cov.n_copies}} bonded (${{cov.copies[0].d_A}} Å)` : (LANG==='en'?'not requested':'指定なし');

  const items = [
    [LANG==='en'?'1. Unaligned Symmetry RMSD':'1. 非重ね合わせ対称考慮 RMSD', rmsd],
    [LANG==='en'?'2. 3D CIP Stereochemistry':'2. 3D座標 CIP 立体化学判定', st],
    [LANG==='en'?'3. Metal First-Shell Jaccard':'3. 金属第一配位圏 Jaccard一致度', metTxt],
    [LANG==='en'?'4. Covalent Intermediate Bond':'4. 共有結合中間体チェック', covTxt]
  ];
  document.getElementById('cards').innerHTML = items.map(x=>`<div class="card"><div class="lbl">${{x[0]}}</div><div class="val" style="font-size:14.5px">${{x[1]}}</div></div>`).join('');

  const sv = R.nac_sensitivity;
  const np = document.getElementById('nac-panel');
  if(sv && sv.ok){{
    np.style.display = 'block';
    const copies = sv.per_copy || (R.nac && R.nac.copies) || [{{pair: (R.nac&&R.nac.pair)||'Nu···Ele', d_A: sv.d_min_A}}, {{pair:'Chain B copy', d_A: sv.d_max_A}}];
    document.getElementById('nac-rows').innerHTML = copies.map((c,k)=>{{
      const d = c.d_A ?? c.d;
      const pass = d <= cut;
      return `<div>Copy #${{k+1}} (${{c.pair||c.chain||'complex'}}): d = <b>${{d}} Å</b> &le; ${{cut.toFixed(2)}} Å &rarr; <span class="${{pass?'pill-ok':'pill-no'}}">${{pass?'NAC PASS':'OUTSIDE WINDOW'}}</span></div>`;
    }}).join('') + `<div style="margin-top:8px;color:#475569;font-family:sans-serif;font-size:12.5px">Crystal copy spread = <b>${{sv.spread_A}} Å</b> (binary pass/fail flips at <b>${{sv.flip_at_A}} Å</b>). Blind DOFs reported: ${{(sv.blind_to||[]).join(', ')}}</div>`;
  }} else {{
    np.style.display = 'none';
  }}
  document.getElementById('raw-json').textContent = JSON.stringify(R, null, 2);
}}
renderTabs(); render();
</script>
</body>
</html>"""
