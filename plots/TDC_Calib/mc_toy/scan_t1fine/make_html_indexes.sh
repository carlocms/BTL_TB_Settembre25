#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="${1:-/eos/home-c/cgiraldi/www/MTD/MTDTB_CERN_Sep25/TDC_STUDIES/scanTDCByT1fine_allChannels}"

if [[ ! -d "$ROOT_DIR" ]]; then
  echo "[ERROR] Directory does not exist: $ROOT_DIR"
  exit 1
fi

python3 - "$ROOT_DIR" <<'PY'
import html
import os
import sys
from pathlib import Path
from urllib.parse import quote

root = Path(sys.argv[1]).resolve()

CSS = r"""
:root{--bg:#f6f8fb;--card:#fff;--text:#1f2937;--muted:#6b7280;--line:#dbe2ea;--accent:#2457a6}
*{box-sizing:border-box} body{margin:0;font-family:Arial,Helvetica,sans-serif;background:var(--bg);color:var(--text)}
header{background:#fff;border-bottom:1px solid var(--line);padding:18px 26px;position:sticky;top:0;z-index:10}
.header-row{display:flex;align-items:baseline;justify-content:space-between;gap:20px;flex-wrap:wrap}
h1{margin:0;font-size:24px;font-weight:650}.cms{font-size:15px;color:var(--muted)}
main{max-width:1500px;margin:0 auto;padding:24px}.breadcrumbs{margin:0 0 20px;font-size:14px;color:var(--muted)}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
.section-title{margin:28px 0 12px;font-size:19px}.folder-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(245px,1fr));gap:12px}
.folder-card{display:block;padding:15px 16px;background:var(--card);border:1px solid var(--line);border-radius:9px;font-weight:600}
.folder-card:hover{border-color:#9eb7de;text-decoration:none}.plot-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(390px,1fr));gap:18px}
.plot-card{background:var(--card);border:1px solid var(--line);border-radius:10px;overflow:hidden}.plot-title{padding:11px 13px;border-bottom:1px solid var(--line);font-size:14px;font-weight:600;overflow-wrap:anywhere}
.plot-preview{width:100%;height:330px;border:0;display:block;background:#fff}.plot-actions{padding:9px 13px 12px;font-size:13px}.empty{padding:16px;background:var(--card);border:1px solid var(--line);border-radius:8px;color:var(--muted)}
.footer{margin-top:36px;padding-top:16px;border-top:1px solid var(--line);color:var(--muted);font-size:12px}
@media(max-width:700px){main{padding:14px}.plot-grid{grid-template-columns:1fr}.plot-preview{height:280px}}
"""

SPECIAL_TITLES = {
    "summary": "Summary plots — all DUT channels",
    "per_channel": "Per-channel plots",
    "scan_variables": "Scan variables",
    "qT1": "qT1 reconstruction",
    "time": "Reconstructed time",
    "consecutive_steps": "Consecutive time differences",
    "histograms": "Consecutive-time histograms",
}

def nice_name(name: str) -> str:
    if name in SPECIAL_TITLES:
        return SPECIAL_TITLES[name]
    if name.startswith("bar") and "_TAC" in name:
        parts = name.split("_")
        try:
            bar = parts[0].replace("bar", "")
            side = parts[1]
            tac = parts[2].replace("TAC", "")
            return f"Bar {bar} — Side {side} — TAC ID {tac}"
        except Exception:
            pass
    if name.startswith("th") and "_TAC" in name:
        return name.replace("_", " — ")
    return name.replace("_", " ")

def rel_href(target: Path, current: Path) -> str:
    rel = os.path.relpath(target, current)
    return "/".join(quote(part) for part in Path(rel).parts)

def breadcrumb_html(current: Path) -> str:
    rel = current.relative_to(root)
    crumbs = [f'<a href="{rel_href(root,current)}/">TDC scan</a>']
    cursor = root
    for part in rel.parts:
        cursor = cursor / part
        if cursor == current:
            crumbs.append(html.escape(nice_name(part)))
        else:
            crumbs.append(f'<a href="{rel_href(cursor,current)}/">{html.escape(nice_name(part))}</a>')
    return " &nbsp;/&nbsp; ".join(crumbs)

def channel_sort_key(p: Path):
    name = p.name
    if name.startswith("bar"):
        try:
            parts = name.split("_")
            bar = int(parts[0][3:])
            side = 0 if parts[1] == "L" else 1
            return (0, bar, side, name)
        except Exception:
            pass
    order = {"summary":0,"per_channel":1,"scan_variables":0,"qT1":1,"time":2,"consecutive_steps":3,"histograms":4}
    return (1, order.get(name,100), 0, name)

def write_index(current: Path):
    subdirs = sorted([p for p in current.iterdir() if p.is_dir() and not p.name.startswith('.')], key=channel_sort_key)
    pdfs = sorted([p for p in current.iterdir() if p.is_file() and p.suffix.lower()=='.pdf'], key=lambda p:p.name.lower())
    title = nice_name(current.name) if current != root else "TDC calibration studies — single-channel t1fine scan"
    out = ["<!DOCTYPE html>",'<html lang="en">',"<head>",'<meta charset="utf-8">','<meta name="viewport" content="width=device-width, initial-scale=1">',f"<title>{html.escape(title)}</title>",f"<style>{CSS}</style>","</head>","<body>","<header>",'<div class="header-row">',f"<h1>{html.escape(title)}</h1>",'<div class="cms">CMS MTD — BTL Test Beam · Private work</div>',"</div>","</header>","<main>",f'<div class="breadcrumbs">{breadcrumb_html(current)}</div>']

    if subdirs:
        heading = "DUT channels" if current.name == "per_channel" else "Navigation"
        out += [f'<h2 class="section-title">{heading}</h2>','<div class="folder-grid">']
        for d in subdirs:
            out.append(f'<a class="folder-card" href="{rel_href(d,current)}/">{html.escape(nice_name(d.name))}</a>')
        out.append("</div>")

    if pdfs:
        out += ['<h2 class="section-title">Plots</h2>','<div class="plot-grid">']
        for pdf in pdfs:
            href = quote(pdf.name)
            label = pdf.stem.replace("_", " ")
            out += ['<div class="plot-card">',f'<div class="plot-title">{html.escape(label)}</div>',f'<iframe class="plot-preview" src="{href}#toolbar=0&navpanes=0&view=FitH" title="{html.escape(pdf.name)}"></iframe>','<div class="plot-actions">',f'<a href="{href}" target="_blank" rel="noopener">Open PDF</a>',"</div>","</div>"]
        out.append("</div>")

    if not subdirs and not pdfs:
        out.append('<div class="empty">No PDF plots or subdirectories found in this folder.</div>')

    out += ['<div class="footer">Automatically generated index for the TDC calibration study.</div>',"</main>","</body>","</html>"]
    (current/"index.html").write_text("\n".join(out), encoding="utf-8")

# Generate an index in every existing directory under the ROOT tree.
dirs = [root] + [p for p in root.rglob('*') if p.is_dir()]
dirs.sort(key=lambda p:(len(p.parts), str(p)))
for d in dirs:
    write_index(d)
    print(f"[OK] {d/'index.html'}")
print(f"\nGenerated {len(dirs)} index.html files under:\n{root}")
PY
