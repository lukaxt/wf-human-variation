"""Compare ClinVar-annotated SNPs across samples.

Reads the ClinVar VCF that wf-human-variation writes for each sample
(`<outdir>/<sample>/02_snp/<sample>.wf_snp_clinvar.vcf.gz`) and writes a single,
self-contained HTML report comparing the samples side by side.

This module only uses the Python standard library, so it can be run inside the
workflow container (`workflow-glue report_clinvar_compare ...`) or directly on any
machine with Python >= 3.8 (`python3 report_clinvar_compare.py ...`).
"""
import argparse
import datetime
import glob
import gzip
import html
import json
import os
import re
import sys
from urllib.parse import unquote

DEFAULT_STAGE_DIR = "02_snp"
VCF_SUFFIX = ".wf_snp_clinvar.vcf.gz"
DEFAULT_REPORT_NAME = "wf-human-clinvar-comparison.html"

# ClinVar significance classes, most severe first. The order is also the default
# sort order of the variant table.
CLASSES = [
    "Pathogenic",
    "Likely pathogenic",
    "Conflicting",
    "Uncertain significance",
    "Likely benign",
    "Benign",
    "Other",
]
# Classes counted as "clinically relevant" for the chart and the sharing summary.
RELEVANT = CLASSES[:4]
CLASS_COLOURS = {
    "Pathogenic": ("#b3261e", "#f2706a"),
    "Likely pathogenic": ("#d9680b", "#f0944a"),
    "Conflicting": ("#8a3fa5", "#c08ad6"),
    "Uncertain significance": ("#b8860b", "#e0b840"),
    "Likely benign": ("#2f7f8f", "#6bbccc"),
    "Benign": ("#2e7d32", "#6cc070"),
    "Other": ("#6b6b6b", "#a8a8a8"),
}


# --------------------------------------------------------------------------- parsing
def classify(clnsig):
    """Map a ClinVar CLNSIG string to one of CLASSES."""
    if not clnsig:
        return "Other"
    # CLNSIG uses underscores ("Likely_pathogenic"); accept spaces too, as the value
    # may already have been cleaned for display.
    tokens = [t.strip().replace(" ", "_") for t in re.split(r"[/|,]", clnsig.lower()) if t.strip()]
    if any(t.startswith("conflicting") for t in tokens):
        return "Conflicting"
    if "pathogenic" in tokens:
        return "Pathogenic"
    if "likely_pathogenic" in tokens:
        return "Likely pathogenic"
    if "uncertain_significance" in tokens:
        return "Uncertain significance"
    if "benign" in tokens:
        return "Benign"
    if "likely_benign" in tokens:
        return "Likely benign"
    return "Other"


def zygosity(gt):
    """Classify a genotype string as het, hom, hemi or missing."""
    if not gt:
        return "missing"
    alleles = re.split(r"[/|]", gt)
    called = [a for a in alleles if a not in (".", "")]
    if not called:
        return "missing"
    if len(called) == 1:
        return "hemi" if called[0] != "0" else "ref"
    if len(set(called)) > 1:
        return "het"
    return "hom" if called[0] != "0" else "ref"


def _clean(value):
    """Decode a ClinVar INFO value for display."""
    return unquote(value).replace("_", " ").strip()


def _parse_info(info):
    out = {}
    for item in info.split(";"):
        if not item or item == ".":
            continue
        key, _, val = item.partition("=")
        out[key] = val
    return out


def _first_ann(ann):
    """Return (gene, consequence, hgvs_c, hgvs_p) from the first SnpEff ANN entry."""
    if not ann:
        return "", "", "", ""
    fields = ann.split(",")[0].split("|")
    fields += [""] * (11 - len(fields))
    return fields[3], fields[1].replace("&", ", ").replace("_", " "), fields[9], fields[10]


def parse_clinvar_vcf(path):
    """Parse one ClinVar VCF into {(chrom, pos, ref, alt): record}."""
    variants = {}
    try:
        handle = gzip.open(path, "rt", encoding="utf-8", errors="replace")
        lines = list(handle)
        handle.close()
    except (OSError, EOFError) as exc:
        sys.stderr.write(f"WARNING: could not read {path}: {exc}\n")
        return variants
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8:
            continue
        chrom, pos, _id, ref, alt, qual, filt, info = cols[:8]
        info_d = _parse_info(info)
        clnsig = _clean(info_d.get("CLNSIG", ""))
        gene, csq, hgvs_c, hgvs_p = _first_ann(info_d.get("ANN", ""))
        if not gene and info_d.get("GENEINFO"):
            gene = info_d["GENEINFO"].split(":")[0]
        gt = dp = gq = ""
        if len(cols) >= 10:
            fmt = cols[8].split(":")
            vals = cols[9].split(":")
            sample = dict(zip(fmt, vals))
            gt, dp, gq = sample.get("GT", ""), sample.get("DP", ""), sample.get("GQ", "")
        variants[(chrom, int(pos), ref, alt)] = {
            "gene": gene,
            "csq": csq,
            "hgvs_c": hgvs_c,
            "hgvs_p": unquote(hgvs_p),
            "clnsig": clnsig,
            "cls": classify(clnsig),
            "cond": "; ".join(
                c for c in (_clean(x) for x in info_d.get("CLNDN", "").split("|")) if c
            ),
            "rev": _clean(info_d.get("CLNREVSTAT", "").replace(",", ", ")),
            "gt": gt,
            "zyg": zygosity(gt),
            "filter": filt,
            "dp": dp,
            "gq": gq,
        }
    return variants


def discover(outdir, stage_dir=DEFAULT_STAGE_DIR):
    """Find <outdir>/<sample>/<stage_dir>/*<VCF_SUFFIX> files. Returns {sample: path}."""
    found = {}
    pattern = os.path.join(outdir, "*", stage_dir, "*" + VCF_SUFFIX)
    for path in sorted(glob.glob(pattern)):
        sample = os.path.basename(os.path.dirname(os.path.dirname(path)))
        if sample.startswith("."):
            continue
        found[sample] = path
    return found


# ----------------------------------------------------------------------- data model
def _chrom_key(chrom):
    name = re.sub(r"^chr", "", chrom, flags=re.I)
    if name.isdigit():
        return (0, int(name), "")
    return (1, 0, {"X": "x", "Y": "y", "M": "z", "MT": "z"}.get(name.upper(), name))


def build_data(parsed):
    """Combine per-sample variants into one comparison dataset."""
    samples = list(parsed)
    keys = set()
    for variants in parsed.values():
        keys.update(variants)

    def sort_key(key):
        # severity first, then genomic position
        for variants in parsed.values():
            if key in variants:
                rank = CLASSES.index(variants[key]["cls"])
                break
        return (rank, _chrom_key(key[0]), key[1], key[2], key[3])

    rows = []
    for key in sorted(keys, key=sort_key):
        annot = next(parsed[s][key] for s in samples if key in parsed[s])
        gts = []
        for s in samples:
            rec = parsed[s].get(key)
            gts.append(
                None if rec is None
                else [rec["gt"], rec["zyg"], rec["filter"], rec["dp"], rec["gq"]]
            )
        rows.append([
            key[0], key[1], key[2], key[3], annot["gene"], annot["csq"],
            annot["hgvs_c"], annot["hgvs_p"], annot["cls"], annot["clnsig"],
            annot["cond"], annot["rev"], gts,
        ])
    return {"samples": samples, "classes": CLASSES, "variants": rows}


def summarise(parsed):
    """Per-sample counts and pairwise sharing statistics."""
    samples = list(parsed)
    per_sample = {}
    for s, variants in parsed.items():
        counts = {c: 0 for c in CLASSES}
        het = hom = 0
        for rec in variants.values():
            counts[rec["cls"]] += 1
            if rec["zyg"] == "het":
                het += 1
            elif rec["zyg"] in ("hom", "hemi"):
                hom += 1
        per_sample[s] = {"total": len(variants), "classes": counts, "het": het, "hom": hom}

    def key_set(s, relevant_only):
        return {
            k for k, r in parsed[s].items() if not relevant_only or r["cls"] in RELEVANT
        }

    def matrix(relevant_only):
        sets = {s: key_set(s, relevant_only) for s in samples}
        mat = {}
        for a in samples:
            for b in samples:
                inter = len(sets[a] & sets[b])
                union = len(sets[a] | sets[b])
                mat[(a, b)] = (inter, (100.0 * inter / union) if union else 100.0)
        return mat

    # sharing of the clinically relevant variants
    rel_sets = {s: key_set(s, True) for s in samples}
    all_rel = set().union(*rel_sets.values()) if samples else set()
    n = len(samples)
    in_all = sum(1 for k in all_rel if all(k in rel_sets[s] for s in samples))
    unique = {s: sum(1 for k in rel_sets[s] if not any(k in rel_sets[o] for o in samples if o != s))
              for s in samples}
    return {
        "per_sample": per_sample,
        "matrix_relevant": matrix(True),
        "matrix_all": matrix(False),
        "relevant_union": len(all_rel),
        "relevant_in_all": in_all,
        "relevant_in_some": len(all_rel) - in_all - sum(unique.values()) if n > 1 else 0,
        "relevant_unique": unique,
    }


# ------------------------------------------------------------------------ rendering
def _chart_svg(stats, samples):
    """Horizontal stacked bars of the clinically relevant classes per sample."""
    row_h, label_w, pad_r, top = 30, 190, 70, 8
    width = 900
    totals = {s: sum(stats["per_sample"][s]["classes"][c] for c in RELEVANT) for s in samples}
    max_total = max(list(totals.values()) + [1])
    plot_w = width - label_w - pad_r
    height = top + row_h * len(samples) + 8
    parts = [
        f'<svg viewBox="0 0 {width} {height}" role="img" '
        f'aria-label="Clinically relevant ClinVar variants per sample" class="chart">'
    ]
    for i, s in enumerate(samples):
        y = top + i * row_h
        label = html.escape(s if len(s) <= 26 else s[:25] + "…")
        parts.append(
            f'<text x="{label_w - 10}" y="{y + 18}" text-anchor="end" class="axis">{label}'
            f"<title>{html.escape(s)}</title></text>"
        )
        x = label_w
        for cls in RELEVANT:
            count = stats["per_sample"][s]["classes"][cls]
            w = plot_w * count / max_total
            if count:
                cid = CLASSES.index(cls)
                parts.append(
                    f'<rect x="{x:.1f}" y="{y + 4}" width="{max(w, 1.5):.1f}" height="20" '
                    f'class="c{cid}"><title>{html.escape(s)} · {cls}: {count}</title></rect>'
                )
            x += w
        parts.append(
            f'<text x="{x + 8:.1f}" y="{y + 18}" class="axis">{totals[s]}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def _legend(classes):
    return "".join(
        f'<span class="key"><i class="sw c{CLASSES.index(c)}"></i>{html.escape(c)}</span>'
        for c in classes
    )


def _overview_table(stats, samples, sources):
    head = "".join(f"<th>{html.escape(c)}</th>" for c in CLASSES)
    rows = []
    for s in samples:
        st = stats["per_sample"][s]
        cells = "".join(f"<td>{st['classes'][c]:,}</td>" for c in CLASSES)
        rows.append(
            f"<tr><th scope='row' title='{html.escape(sources[s])}'>{html.escape(s)}</th>"
            f"<td>{st['total']:,}</td>{cells}<td>{st['het']:,}</td><td>{st['hom']:,}</td></tr>"
        )
    return (
        "<div class='scroll'><table class='grid'><thead><tr><th>Sample</th><th>ClinVar variants</th>"
        f"{head}<th>Het</th><th>Hom/hemi</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>"
    )


def _matrix_table(mat, samples, caption):
    head = "".join(f"<th>{html.escape(s)}</th>" for s in samples)
    rows = []
    for a in samples:
        cells = []
        for b in samples:
            inter, pct = mat[(a, b)]
            alpha = 0.08 + 0.62 * pct / 100.0
            cells.append(
                f"<td style='background:rgba(46,125,160,{alpha:.2f})' "
                f"title='{inter:,} shared variants'>{pct:.0f}%<small>{inter:,}</small></td>"
            )
        rows.append(f"<tr><th scope='row'>{html.escape(a)}</th>{''.join(cells)}</tr>")
    return (
        f"<p class='note'>{caption}</p><div class='scroll'><table class='grid matrix'>"
        f"<thead><tr><th></th>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table></div>"
    )


def _class_css():
    light = "".join(
        f".c{i}{{fill:{CLASS_COLOURS[c][0]};background:{CLASS_COLOURS[c][0]}}}"
        for i, c in enumerate(CLASSES)
    )
    dark = "".join(
        f".c{i}{{fill:{CLASS_COLOURS[c][1]};background:{CLASS_COLOURS[c][1]}}}"
        for i, c in enumerate(CLASSES)
    )
    return light, dark


_CSS = """
:root{--bg:#fff;--fg:#1c1e21;--muted:#5d6570;--line:#dfe3e8;--panel:#f6f8fa;--accent:#2b6f93;--hom:#1f3d52;--het:#8fb8cf}
@media (prefers-color-scheme: dark){:root:not([data-theme=light]){--bg:#15181c;--fg:#e6e8eb;--muted:#9aa3ad;--line:#2d333b;--panel:#1c2026;--accent:#6fb1d1;--hom:#a9d3e8;--het:#35586b}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
main{max-width:1280px;margin:0 auto;padding:24px 16px 64px}h1{font-size:1.6rem;margin:0 0 4px}h2{font-size:1.2rem;margin:36px 0 8px}
.sub,.note,small{color:var(--muted)}.note{margin:4px 0 8px;font-size:.9rem}small{display:block;font-size:.72rem}
.scroll{overflow-x:auto;border:1px solid var(--line);border-radius:8px}
table{border-collapse:collapse;width:100%}th,td{padding:6px 10px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
.grid td{text-align:right;font-variant-numeric:tabular-nums}.grid thead th{background:var(--panel);text-align:right;font-weight:600;white-space:nowrap}
.grid thead th:first-child,.grid tbody th{text-align:left}.grid tbody th{font-weight:600}.matrix td{text-align:center;min-width:72px}
tbody tr:last-child td,tbody tr:last-child th{border-bottom:0}
.chart{width:100%;height:auto;display:block}.axis{font-size:12px;fill:var(--fg)}
.key{display:inline-flex;align-items:center;gap:6px;margin-right:14px;font-size:.85rem}.sw{width:12px;height:12px;border-radius:3px;display:inline-block}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:16px 0}
.card{background:var(--panel);border:1px solid var(--line);border-radius:10px;padding:12px 14px}.card b{display:block;font-size:1.6rem;line-height:1.2}
.controls{display:flex;flex-wrap:wrap;gap:12px 20px;align-items:center;margin:8px 0 12px}.controls label{display:inline-flex;align-items:center;gap:5px;cursor:pointer;font-size:.9rem}
input[type=search],select,button{font:inherit;color:inherit;background:var(--bg);border:1px solid var(--line);border-radius:6px;padding:5px 9px}button{cursor:pointer}button:hover{border-color:var(--accent)}
#vt{font-size:.88rem}#vt thead th{position:sticky;top:0;background:var(--panel);cursor:pointer;white-space:nowrap;z-index:1}#vt td.gt{text-align:center;white-space:nowrap}
.chip{display:inline-block;padding:1px 8px;border-radius:999px;font-size:.78rem;color:#fff;white-space:nowrap}.chip.cls0,.chip.cls1,.chip.cls2,.chip.cls3,.chip.cls4,.chip.cls5,.chip.cls6{color:#fff}
.zy{display:inline-block;min-width:44px;padding:1px 6px;border-radius:5px;font-size:.78rem;border:1px solid var(--line)}.zy.hom,.zy.hemi{background:var(--hom);color:var(--bg);border-color:var(--hom)}.zy.het{background:var(--het);color:var(--fg);border-color:var(--het)}.zy.none{color:var(--muted);border-style:dashed}
.warn{border-left:4px solid #d9680b;background:var(--panel);padding:8px 12px;border-radius:0 8px 8px 0;margin:12px 0}code{font-size:.85em;background:var(--panel);padding:1px 5px;border-radius:4px}
.scrollv{max-height:70vh;overflow:auto;border:1px solid var(--line);border-radius:8px}
"""

_JS = r"""
(function(){
const D=JSON.parse(document.getElementById('data').textContent);
const S=D.samples,N=S.length,CL=D.classes;
const I={chrom:0,pos:1,ref:2,alt:3,gene:4,csq:5,hc:6,hp:7,cls:8,sig:9,cond:10,rev:11,gts:12};
const on=new Set(CL.slice(0,4)),st={mode:'all',q:'',sort:null,dir:1,limit:200};
const $=id=>document.getElementById(id);
const cc=$('classes');
CL.forEach((c,i)=>{const l=document.createElement('label'),b=document.createElement('input');b.type='checkbox';b.checked=on.has(c);
 b.onchange=()=>{b.checked?on.add(c):on.delete(c);st.limit=200;draw()};l.append(b,' ',c);cc.append(l)});
$('mode').onchange=e=>{st.mode=e.target.value;st.limit=200;draw()};
$('q').oninput=e=>{st.q=e.target.value.trim().toLowerCase();st.limit=200;draw()};
$('more').onclick=()=>{st.limit+=500;draw()};
const nIn=v=>v[I.gts].filter(x=>x).length;
const zset=v=>new Set(v[I.gts].filter(x=>x).map(x=>x[1]));
const modes={all:v=>true,every:v=>nIn(v)===N,notall:v=>nIn(v)<N,unique:v=>nIn(v)===1,zyg:v=>nIn(v)>1&&zset(v).size>1};
const key=v=>v[I.chrom]+':'+v[I.pos]+' '+v[I.ref]+'>'+v[I.alt];
const hay=v=>(key(v)+' '+v[I.gene]+' '+v[I.csq]+' '+v[I.hc]+' '+v[I.hp]+' '+v[I.sig]+' '+v[I.cond]).toLowerCase();
const cr=c=>{const n=c.replace(/^chr/i,'');return /^\d+$/.test(n)?[0,+n]:[1,{X:1,Y:2,M:3,MT:3}[n.toUpperCase()]||9]};
const sorters={variant:(a,b)=>{const x=cr(a[0]),y=cr(b[0]);return x[0]-y[0]||x[1]-y[1]||a[1]-b[1]},gene:(a,b)=>a[I.gene].localeCompare(b[I.gene]),cls:(a,b)=>CL.indexOf(a[I.cls])-CL.indexOf(b[I.cls]),n:(a,b)=>nIn(a)-nIn(b)};
function rows(){let r=D.variants.filter(v=>on.has(v[I.cls])&&modes[st.mode](v)&&(!st.q||hay(v).includes(st.q)));
 if(st.sort&&sorters[st.sort])r=r.slice().sort((a,b)=>st.dir*sorters[st.sort](a,b));return r}
function td(cls,txt){const e=document.createElement('td');if(cls)e.className=cls;if(txt!==undefined)e.textContent=txt;return e}
function draw(){const r=rows(),body=$('vb');body.textContent='';const f=document.createDocumentFragment();
 r.slice(0,st.limit).forEach(v=>{const tr=document.createElement('tr');
  const a=td('');const k=document.createElement('b');k.textContent=key(v);a.append(k);
  if(v[I.hc]||v[I.hp]){const s=document.createElement('small');s.textContent=[v[I.hc],v[I.hp]].filter(Boolean).join(' · ');a.append(s)}tr.append(a);
  const g=td('');g.textContent=v[I.gene];if(v[I.csq]){const s=document.createElement('small');s.textContent=v[I.csq];g.append(s)}tr.append(g);
  const c=td('');const ch=document.createElement('span');ch.className='chip c'+CL.indexOf(v[I.cls]);ch.textContent=v[I.cls];ch.title=v[I.sig];c.append(ch);
  if(v[I.rev]){const s=document.createElement('small');s.textContent=v[I.rev];c.append(s)}tr.append(c);
  tr.append(td('',v[I.cond]));
  v[I.gts].forEach(x=>{const e=td('gt');const z=document.createElement('span');
   if(x){z.className='zy '+x[1];z.textContent=x[0]||'·';z.title='GT '+x[0]+(x[2]&&x[2]!=='PASS'?' · FILTER '+x[2]:'')+(x[3]?' · DP '+x[3]:'')+(x[4]?' · GQ '+x[4]:'')}
   else{z.className='zy none';z.textContent='–';z.title='not called'}e.append(z);tr.append(e)});
  f.append(tr)});body.append(f);
 $('count').textContent=r.length.toLocaleString()+' of '+D.variants.length.toLocaleString()+' variants shown by the current filters'+(r.length>st.limit?' (first '+st.limit+' listed)':'');
 $('more').hidden=r.length<=st.limit}
const hr=$('vh');['Variant|variant','Gene|gene','ClinVar|cls','Condition|'].forEach(h=>{const[p,k]=h.split('|'),th=document.createElement('th');th.textContent=p;
 if(k)th.onclick=()=>{st.dir=st.sort===k?-st.dir:1;st.sort=k;draw()};hr.append(th)});
S.forEach(s=>{const th=document.createElement('th');th.textContent=s;th.title=s+' (click: sort by number of samples with the variant)';th.onclick=()=>{st.dir=st.sort==='n'?-st.dir:-1;st.sort='n';draw()};hr.append(th)});
$('csv').onclick=()=>{const q=x=>'"'+String(x).replace(/"/g,'""')+'"';
 const out=[['chrom','pos','ref','alt','gene','consequence','hgvs_c','hgvs_p','clinvar_class','clnsig','condition','review_status'].concat(S)];
 rows().forEach(v=>out.push([v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7],v[8],v[9],v[10],v[11]].concat(v[12].map(x=>x?x[0]:''))));
 const b=new Blob([out.map(r=>r.map(q).join(',')).join('\n')],{type:'text/csv'}),a=document.createElement('a');
 a.href=URL.createObjectURL(b);a.download='clinvar-comparison-filtered.csv';a.click()};
draw();
})();
"""


def render_html(data, stats, sources, title):
    """Render the complete report page."""
    samples = data["samples"]
    n_vars = len(data["variants"])
    css_light, css_dark = _class_css()
    payload = (
        json.dumps(data, separators=(",", ":"))
        .replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    )
    generated = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    cards = (
        f"<div class='card'><b>{len(samples)}</b>samples compared</div>"
        f"<div class='card'><b>{n_vars:,}</b>distinct ClinVar variants</div>"
        f"<div class='card'><b>{stats['relevant_union']:,}</b>clinically relevant variants<small>"
        "pathogenic, likely pathogenic, conflicting or uncertain</small></div>"
        f"<div class='card'><b>{stats['relevant_in_all']:,}</b>relevant variants in all samples</div>"
    )
    unique_rows = "".join(
        f"<tr><th scope='row'>{html.escape(s)}</th><td>{stats['relevant_unique'][s]:,}</td></tr>"
        for s in samples
    )
    warn = ""
    if len(samples) < 2:
        warn = ("<div class='warn'>Only one sample was found, so there is nothing to compare "
                "yet. Add more samples and re-run.</div>")
    empty = [s for s in samples if stats["per_sample"][s]["total"] == 0]
    if empty:
        warn += (
            "<div class='warn'>No ClinVar variants for: "
            f"<b>{html.escape(', '.join(empty))}</b>. Either the ClinVar file is empty (for example the "
            "genome build is not hg19/hg38, or annotation was off) or the sample has no ClinVar hits. "
            "These samples count as having no variants in the comparisons below.</div>")
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)}</title>
<style>{_CSS}{css_light}
@media (prefers-color-scheme: dark){{:root:not([data-theme=light]) .chip{{color:#111}}{css_dark}}}</style></head>
<body><main>
<h1>{html.escape(title)}</h1>
<p class="sub">Variants with a ClinVar clinical significance (<code>CLNSIG</code>) in the SNP calls of each sample.
Generated {generated}.</p>
{warn}
<div class="cards">{cards}</div>

<h2>Clinically relevant variants per sample</h2>
<p class="note">Pathogenic, likely pathogenic, conflicting and uncertain-significance variants.</p>
<div>{_legend(RELEVANT)}</div>
{_chart_svg(stats, samples)}

<h2>All ClinVar classes</h2>
{_overview_table(stats, samples, sources)}
<p class="note">Het and hom/hemi count genotypes of all ClinVar variants in the sample. Hover a sample name to see the file it was read from.</p>

<h2>Sharing between samples</h2>
<div class="scroll" style="max-width:420px"><table class="grid"><thead><tr><th>Sample</th><th>Relevant variants unique to it</th></tr></thead><tbody>{unique_rows}</tbody></table></div>
{_matrix_table(stats['matrix_relevant'], samples, 'Concordance of clinically relevant variants: percent identical (Jaccard index) and number of shared variants.')}
{_matrix_table(stats['matrix_all'], samples, 'Concordance of all ClinVar-annotated variants (dominated by common benign variants).')}

<h2>Variant comparison</h2>
<div class="controls" id="classes" aria-label="ClinVar classes to show"></div>
<div class="controls">
<label>Show <select id="mode"><option value="all">all variants</option><option value="every">in every sample</option>
<option value="notall">not in every sample</option><option value="unique">in exactly one sample</option>
<option value="zyg">zygosity differs between samples</option></select></label>
<label>Search <input type="search" id="q" placeholder="gene, position, condition…" size="26"></label>
<button id="csv" type="button">Download filtered table (CSV)</button>
</div>
<p class="note" id="count"></p>
<div class="scrollv"><table id="vt"><thead><tr id="vh"></tr></thead><tbody id="vb"></tbody></table></div>
<p><button id="more" type="button" hidden>Show 500 more</button></p>
<p class="note">Genotype cells: dark = homozygous/hemizygous, light = heterozygous, dashed = variant not called in that sample.
Click the Variant, Gene or ClinVar header to sort; click a sample name to sort by how many samples carry the variant.</p>

<script id="data" type="application/json">{payload}</script>
<script>{_JS}</script>
</main></body></html>
"""
    return page


# ---------------------------------------------------------------------------- CLI
def main(args):
    """Entry point."""
    sources = {}
    if args.vcf:
        for item in args.vcf:
            name, sep, path = item.partition("=")
            if not sep or not name or not path:
                raise SystemExit(f"--vcf expects NAME=PATH, got '{item}'")
            sources[name] = path
    if args.outdir:
        for name, path in discover(args.outdir, args.stage_dir).items():
            sources.setdefault(name, path)
    if args.samples:
        missing = [s for s in args.samples if s not in sources]
        if missing:
            sys.stderr.write(f"WARNING: no ClinVar VCF found for: {', '.join(missing)}\n")
        sources = {s: sources[s] for s in args.samples if s in sources}
    if not sources:
        raise SystemExit(
            "No ClinVar VCFs found. Expected "
            f"<outdir>/<sample>/{args.stage_dir}/<sample>{VCF_SUFFIX} "
            "(the workflow must have been run with --snp and --annotation), "
            "or provide files with --vcf NAME=PATH."
        )
    output = args.output or os.path.join(args.outdir or ".", DEFAULT_REPORT_NAME)

    parsed = {}
    for name, path in sources.items():
        parsed[name] = parse_clinvar_vcf(path)
        sys.stderr.write(f"{name}: {len(parsed[name]):,} ClinVar variants from {path}\n")
    data = build_data(parsed)
    stats = summarise(parsed)
    page = render_html(data, stats, sources, args.title)
    out_dir = os.path.dirname(os.path.abspath(output))
    os.makedirs(out_dir, exist_ok=True)
    with open(output, "w", encoding="utf-8") as fh:
        fh.write(page)
    sys.stderr.write(f"Written report to '{output}'.\n")


def argparser():
    """Create argument parser (workflow-glue convention: add_help=False)."""
    parser = argparse.ArgumentParser(
        "report_clinvar_compare",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        add_help=False)
    parser.add_argument(
        "--outdir",
        help="Workflow output directory containing one sub-folder per sample. "
             "ClinVar VCFs are found at <outdir>/<sample>/<stage_dir>/<sample>"
             f"{VCF_SUFFIX}.")
    parser.add_argument(
        "--vcf", action="append", metavar="NAME=PATH",
        help="Explicit ClinVar VCF for a sample (repeatable). Takes precedence over "
             "files found through --outdir.")
    parser.add_argument(
        "--samples", nargs="+",
        help="Only compare these samples (default: every sample found).")
    parser.add_argument(
        "--stage_dir", default=DEFAULT_STAGE_DIR,
        help="Name of the sample sub-folder holding the SNP results.")
    parser.add_argument(
        "--output",
        help=f"Report file (default: <outdir>/{DEFAULT_REPORT_NAME}).")
    parser.add_argument(
        "--title", default="wf-human-variation: ClinVar comparison across samples",
        help="Report title.")
    return parser


if __name__ == "__main__":
    main(argparse.ArgumentParser(parents=[argparser()]).parse_args())
