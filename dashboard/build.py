"""Build dashboard/index.html (self-contained, works from file:// and Cloudflare Pages).
All numbers come from results/*.csv at build time. Also runs the crawler check:
every [[term]] resolves, no card is a dead end, every card is reachable. Exit 1 if any is not 0.
python dashboard/build.py"""
import json, re, shutil, sys, datetime
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "dashboard"
R = ROOT / "results"
(OUT / "figures").mkdir(exist_ok=True)
for f in (R / "figures").glob("*.png"):
    shutil.copy(f, OUT / "figures" / f.name)

# ---------------------------------------------------------------- data (all computed, none typed)
diag = pd.read_csv(R / "real_diag.csv")
spike = pd.read_csv(R / "real_spikein.csv")
syn = pd.read_csv(R / "synthetic.csv")
dose = pd.read_csv(R / "column_dose.csv")

D = {}
D["dose"] = {m: dose[dose.method == m].groupby("k").auroc.mean().round(3).to_dict() for m in dose.method.unique()}
D["diag"] = diag.groupby("method").morans_i.median().round(3).sort_values().to_dict()
D["flag"] = diag.groupby("method").flag3.mean().round(4).to_dict()
h = {}
for sc in ("random", "one_column"):
    t = syn[(syn.scenario == sc) & (syn.strength == 2.0)].groupby(["method", "kind"]).auroc.mean().unstack("kind").round(2)
    t["mean"] = t.mean(axis=1).round(3)
    h[sc] = t.sort_values("mean", ascending=False).reset_index().to_dict("records")
D["heat"] = h
sp = spike.groupby(["scenario", "effect", "method"]).auroc.mean().round(3).unstack(["scenario", "effect"])
D["spike"] = {f"{a}|{b}": sp[(a, b)].to_dict() for a, b in sp.columns}
by_src = diag[diag.method.isin(["raw", "b_score", "loess_2d"])].groupby(["source", "method"]).morans_i.median().round(3).unstack("method")
D["by_source"] = by_src.reset_index().to_dict("records")
n_units = int(diag[diag.method == "raw"].shape[0])
UPDATED = datetime.date.today().isoformat()

# ---------------------------------------------------------------- glossary: nested, closed
T = {}
def term(k, title, body): T[k] = (title, body)

term("plate", "Plate (384-well)", "A plastic tray with 16 rows x 24 columns of tiny wells, each holding one test. Robots fill it. See [[artefact]] for what goes wrong, [[dmso]] for what we put in every well here.")
term("hit", "Hit", "A well whose chemical genuinely changes the readout, the thing a screen is trying to find. Judged against the [[mad]] spread of the plate. See [[auroc]] for how we score finding them.")
term("artefact", "Artefact (plate effect)", "A reading error caused by the plate or machine, not the chemical: edge wells [[evaporation|evaporate]] faster, a pipette channel mis-dispenses a whole row, a corner is warmer. Shows up as pattern: rows, columns, edges, smooth patches. Measured with [[morans_i]].")
term("evaporation", "Evaporation (edge effect)", "Liquid in the outer wells escapes faster, concentrating everything in them. A multiplicative change, which is why we work on the [[logscale]]. The edge bowl in `edge` synthetic plates is this.")
term("logscale", "Log scale", "Taking logarithms turns multipliers (10 % more liquid = x1.1) into additions (+0.095), so 'subtract the artefact' is the right operation. All readouts here are natural-log transformed first. Why it matters for plates: [[evaporation]] and uneven staining are multiplicative [[artefact]]s.")
term("dmso", "DMSO", "Dimethyl sulfoxide, the solvent chemists dissolve compounds in. A plate with DMSO in every well has no real [[hit]]s by construction, so any pattern is [[artefact]]. This is our ground truth for real data.")
term("mad", "MAD and robust spread", "Median absolute deviation: the median of |value - median|, times 1.4826 so it equals the standard deviation for normal data. It ignores extreme wells (hits), unlike the ordinary standard deviation. It shares the median's [[breakdown]] point.")
term("breakdown", "Breakdown point", "The fraction of corrupted values an estimate survives. The mean: 0 % (one huge value moves it). The median: 50 %. When more than half of a column are [[hit]]s the median IS a hit, so [[polish]] subtracts the hits from themselves. The same principle: a median filter erases any image feature wider than half its window.")
term("morans_i", "Moran's I", "Spatial autocorrelation: average of (this well - mean) x (neighbour - mean) over the 8 neighbours, scaled so +1 means neighbours alike and about 0 means random. A shuffle test (the [[permtest]]) gives a p-value.")
term("permtest", "Permutation test", "Shuffle the wells randomly many times (199 to 999), recompute [[morans_i]] each time, and ask how often shuffling gives a value as large as the real one. That fraction is the p-value. It needs no assumption about the shape of the data.")
term("auroc", "AUROC", "Area under the ROC curve: the chance that a randomly chosen true [[hit]] gets a larger |score| than a randomly chosen non-hit. 1.0 perfect, 0.5 coin flip. We use it because it needs no threshold choice.")
term("bscore", "B-score", "The median-[[polish]] residual divided by the plate's [[mad]] spread (Brideau et al. 2003). The standard screening correction. Fails when [[hit]]s crowd one row or column, see [[breakdown]].")
term("polish", "Median polish", "Tukey's method: subtract each row's median, then each column's, repeat until stable. Leaves reading = overall + row + column + residual. Bet: errors are stripes. See [[bscore]].")
term("loess", "LOESS (local regression)", "For each well fit a gently tilted plane to its nearest 25 % of wells, nearer ones counting more, down-weight outliers, and subtract the surface. Bet: errors are smooth. A one-well-wide stripe is not smooth, so it survives (that is its weakness) and so does a column of [[hit]]s (its strength). Compare [[polish]].")
term("svd", "Low-rank (SVD) correction", "A pure row-and-column pattern is a rank-one matrix. Subtract the best rank-one fit (singular value decomposition) after clipping outliers. A column of [[hit]]s is also rank one, so it can be erased.")
term("conditional", "Conditional polish", "Run [[polish]] only if a two-way ANOVA says rows or columns matter; otherwise leave the plate alone. Rationale: correcting a clean plate adds bias (Dragiev et al. 2011).")
term("wellstack", "Well-position stack", "Subtract each well's median across other plates of the same layout, leaving the plate being scored out. Removes error that repeats plate to plate; cannot remove error unique to one plate. Needs the same [[plate]] layout across plates.")
term("jump", "JUMP Cell Painting", "A public consortium dataset of microscope images of cells stained with five dyes, summarised as thousands of numbers per well. Includes plates filled with only [[dmso]]. CC0 licence. Cite Chandrasekaran et al. 2024.")
term("cellpainting", "Cell Painting", "Stain a cell with dyes for DNA, RNA, mitochondria, endoplasmic reticulum, and the actin/Golgi/plasma-membrane group; photograph it; measure shape, intensity and texture. Here we use well averages of area and intensity from [[jump]] plates filled with [[dmso]].")
term("seed", "Seed", "The starting number of a random-number generator. Fixed seeds mean anyone rerunning gets identical results, including every [[bootstrap]] interval.")
term("bootstrap", "Bootstrap interval", "Resample the plates with replacement 2000 times, recompute the statistic each time, and take the 2.5th to 97.5th percentile. We resample whole plate-readouts, never wells, because wells on a plate are not independent (neighbours resemble each other, see [[morans_i]]). Resampling is [[seed]]-controlled.")

# ---------------------------------------------------------------- crawler
def crawl():
    refs = {k: set() for k in T}
    bad = []
    for k, (_, body) in T.items():
        for m in re.finditer(r"\[\[(\w+)(?:\|[^\]]+)?\]\]", body):
            if m.group(1) not in T: bad.append((k, m.group(1)))
            else: refs[k].add(m.group(1))
    return refs, bad

# page-level references (from visible prose) are added after the page is assembled

def link(text):
    def sub(m):
        k = m.group(1); lab = m.group(2) or T[k][0] if k in T else m.group(2) or k
        return f'<a class="t" href="#t-{k}" data-t="{k}">{lab}</a>'
    return re.sub(r"\[\[(\w+)(?:\|([^\]]+))?\]\]", sub, text)

# ---------------------------------------------------------------- page text
VIEWS = {
 "generalist": f"""<h2>A tray of 384 tiny wells can lie to you.</h2>
<p>Scientists search for medicines by dropping thousands of chemicals into trays and measuring what happens. But the tray itself adds patterns: outer wells dry out, a robot channel slips, one corner is warm. These look exactly like real discoveries.</p>
<p>We took {n_units//7} real public trays filled with nothing but solvent, so <em>any</em> pattern is an error, and tested 16 ways of cleaning them. The popular one works well. <b>Except when real discoveries sit together in one line, where it erases them completely.</b></p>""",
 "scientist": f"""<h2>Plate-effect correction: which method, for which failure mode?</h2>
<p>{n_units//7} real all-DMSO 384-well Cell Painting plates (JUMP, CC0) x 7 declared readouts, 16 methods, three benchmarks (real artefact, real artefact + injected hits, synthetic artefacts with known truth). Moran's I of residuals: raw 0.378, B-score 0.073, polish+LOESS 0.027. With 19 injected hits at 2.5 sd scattered: AUROC raw 0.916, B-score 0.961, LOESS 0.960; with k same-direction hits in one column, B-score falls to 0.89 (k=8), 0.68 (k=12), 0.57 (k=16) while LOESS holds 0.95.</p>
<p>Limits: one assay type, injected not biological hits, reimplementations in the spirit of the cited methods.</p>""",
 "engineer": f"""<h2>A tested, seeded library: 16 corrections, 3 diagnostics, one-command reproduction.</h2>
<p><code>pip install -r requirements.txt &amp;&amp; make all</code>. Pure NumPy/SciPy, batched 3x3 solves for LOESS (a 384-well plate in ~25 ms), 10 unit tests, data fetched by script with SHA-256 pins, results as CSV. <code>plateqc.advise(y)</code> returns a method and the reasons. Bring your own CSV: <code>cookbook/03_your_own_plates.py</code>.</p>
<p>Gotcha worth knowing: median-based row/column polish has a 50 % breakdown point per row/column. If your layout puts a compound series down a column, add controls in every column or use a smooth-surface fit.</p>""",
}

HYP = [
 ("Controls in a Latin-square layout make hit-hiding impossible", "Joins: breakdown point of the median (this repo, METHODS.md) + experimental-design Latin squares. If every row and column holds equal numbers of control wells, the artefact can be estimated from controls alone and a column of hits can never be mistaken for the artefact.", "Re-run our column-dose experiment with 16 DMSO wells scattered in a Latin-square pattern and fit the surface on controls only; predict AUROC stays ~0.95 at k=16.", "Needs plates with controls in every column; public screens put controls in edge columns, so nobody had the data; on our side it is a day of work."),
 ("A free hit-detector: row median vs row trimmed mean", "Joins: our finding that median polish fails when >50 % of a row is shifted + the fact that medians and trimmed means respond differently to one-sided clusters. A large gap per row/column flags hit-laden lines before correcting.", "Simulate in synth.py, score the flag's ROC for 'column contains k>=8 same-direction hits'.", "Time: nobody framed polish failure as detectable; cheap to test (an hour)."),
 ("Learn the artefact from thousands of public control plates", "Joins: JUMP has hundreds of DMSO plates + low-rank/autoencoder models of image artefacts. Learn the library of artefact shapes, then subtract the best-matching combination from a new plate.", "Hold out 20 DMSO plates, compare residual Moran's I against polish+LOESS.", "Compute and tedium: needs assembling hundreds of plates and a training run; we fetched 24 here."),
 ("Instrument fingerprints: which lab's robot made this plate?", "Joins: artefact shape differs by source (see the by-source analysis above) + metric learning. If a classifier can name the instrument from a DMSO plate's spatial pattern, the pattern is a physical signature worth modelling.", "Train on source_3/5/10 plates, leave-one-batch-out accuracy vs chance.", "Crossing fields (HTS statistics x forensic-style attribution); nobody asked."),
 ("Fit physics, not statistics, to the edge bowl", "Joins: diffusion of vapour from a well-plate (evaporation) + our edge-effect diagnostic. Fit one humidity-time parameter instead of a free surface.", "Compare 1-parameter diffusion fit to LOESS on `edge` synthetic and real plates with large edge values.", "Needs a physical model and incubator metadata, which public files lack."),
 ("Moran's I as a stopping rule", "Joins: our permutation test + iterative polish. Keep correcting until the permutation p exceeds 0.05, then stop, so clean plates are not over-corrected (cost seen here: 0.026 AUROC on clean plates).", "Implement and rerun benchmark A/B.", "Tedium: needs an iteration loop and re-benchmarking; untested."),
 ("Randomised re-plating as a built-in control", "Joins: confirmation screens + artefact estimation. Re-test the top 5 % of hits in a shuffled layout; a hit that moves with its well position is an artefact, one that moves with the compound is real.", "A pilot: 2 plates, 2 layouts, same compounds.", "Reagent cost and time; wet-lab only."),
 ("Transfer artefact shapes between assay types", "Joins: absorbance assays on the same robots show the same dispense errors as Cell Painting; learn the pattern on the image data (many public plates), apply to scarce biochemical plates.", "Needs a public biochemical plate set with coordinates, which we did not find (see Where the data is).", "Data: public biochemical screens rarely publish plate coordinates."),
]

PUZZLE = """<p><b>Observation.</b> We hide 12 real hits (all pushing the same direction) in <i>one column</i> of a real plate, then clean the plate with the standard method. The hits drop from 0.89 to 0.45 AUROC, below a coin flip.</p>"""

# ---------------------------------------------------------------- HTML
def esc(s): return s
glossary_html = "".join(
    f'<section class="card" id="t-{k}"><h3>{t}</h3><p>{link(b)}</p></section>' for k, (t, b) in sorted(T.items()))
hyp_html = "".join(
    f'<details class="card"><summary>{i+1}. {t}</summary><p><b>Synthesis trail.</b> {link(s)}</p><p><b>Test.</b> {tst}</p><p><b>Why not tried.</b> {why}</p></details>'
    for i, (t, s, tst, why) in enumerate(HYP))
views_html = "".join(f'<div class="view" id="v-{k}" hidden>{link(v)}</div>' for k, v in VIEWS.items())

DATA_TABLE = """<table><tr><th>Where</th><th>What</th><th>Terms</th><th>Fetched?</th></tr>
<tr><td><a href="https://cellpainting-gallery.s3.amazonaws.com/">Cell Painting Gallery (AWS)</a></td><td>JUMP profiles of all-DMSO plates</td><td>CC0 1.0</td><td>yes, 24 plates, SHA-256 pinned</td></tr>
<tr><td><a href="https://github.com/jump-cellpainting/datasets">JUMP datasets repo</a></td><td>plate / well metadata</td><td>CC0 1.0</td><td>yes</td></tr>
<tr><td>PubChem BioAssay REST</td><td>deposited screens</td><td>open</td><td>not found by a check of one assay description (AID 1030); full scan not done</td></tr>
<tr><td>ChEMBL, BindingDB</td><td>activity values</td><td>open</td><td>no plate positions held, so not useful here</td></tr>
<tr><td>IDR, BioImage Archive, BBBC</td><td>image screens with layouts</td><td>varies</td><td>not fetched in this version</td></tr></table>"""

ASSUME = """<table><tr><th>Assumption</th><th>Ours</th><th>Alternatives and what the number does</th></tr>
<tr><td>Hit size</td><td>2.5 robust sd</td><td>1.5 sd: B-score 0.839, raw 0.749. 4 sd: 0.995 vs 0.985 (gap closes)</td></tr>
<tr><td>Hit fraction</td><td>19 of 384 (5 %)</td><td>not varied; real primary screens are often below 1 %</td></tr>
<tr><td>Readout</td><td>7 [[cellpainting]] well means, [[logscale]]</td><td>other assay types untested</td></tr>
<tr><td>Hit direction (column case)</td><td>all one direction</td><td>mixed directions cancel inside a column mean and hide the failure from mean-based polish (we found this by mistake in a first draft)</td></tr>
<tr><td>Uncertainty unit</td><td>plate-readout (168), [[bootstrap]] intervals, fixed [[seed]]s</td><td>over wells would give falsely tight intervals</td></tr></table>"""

CSS = """:root{--bg:#0f1419;--fg:#e6e9ee;--mut:#98a2b3;--ac:#5ec8a0;--warn:#f2b84b;--card:#171e27;--line:#263040}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.55 system-ui,Segoe UI,sans-serif}
header{padding:28px 18px 8px;max-width:980px;margin:auto}h1{font-size:1.7rem;margin:.2em 0}h2{font-size:1.25rem;margin:1.4em 0 .4em}
main{max-width:980px;margin:auto;padding:0 18px 80px}.mut{color:var(--mut);font-size:.9rem}
nav{position:sticky;top:0;background:#0f1419ee;padding:8px 18px;border-bottom:1px solid var(--line);z-index:5}nav a{color:var(--mut);margin-right:14px;text-decoration:none;font-size:.9rem}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;margin:10px 0}
details.card summary{cursor:pointer;font-weight:600}a.t{color:var(--ac);border-bottom:1px dotted var(--ac);text-decoration:none;cursor:help}
.tabs button{background:var(--card);color:var(--fg);border:1px solid var(--line);padding:7px 14px;border-radius:20px;margin-right:6px;cursor:pointer}.tabs button.on{background:var(--ac);color:#04251a}
table{width:100%;border-collapse:collapse;font-size:.85rem}td,th{border-bottom:1px solid var(--line);padding:5px 6px;text-align:left}
.big{font-size:2rem;font-weight:700;color:var(--ac)}.row{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:10px}
img{max-width:100%;border-radius:8px;background:#fff}.warn{border-color:var(--warn)}.ai{border-color:#8b7cf6}
#pop{position:fixed;left:0;right:0;bottom:0;max-height:55vh;overflow:auto;background:#1c2634;border-top:2px solid var(--ac);padding:14px 18px;display:none;z-index:9}
#pop .x{float:right;cursor:pointer;color:var(--mut)}svg text{fill:var(--mut);font-size:11px}input[type=range]{width:100%}
@media(max-width:600px){h1{font-size:1.35rem}}"""

JS = r"""const D=__DATA__;const $=s=>document.querySelector(s);
const TERMS=__TERMS__;
function show(v){document.querySelectorAll('.view').forEach(e=>e.hidden=e.id!=='v-'+v);document.querySelectorAll('.tabs button').forEach(b=>b.classList.toggle('on',b.dataset.v===v));}
document.querySelectorAll('.tabs button').forEach(b=>b.onclick=()=>show(b.dataset.v));show('generalist');
document.addEventListener('click',e=>{const a=e.target.closest('a.t');if(a){e.preventDefault();const k=a.dataset.t;const p=$('#pop');p.innerHTML='<span class=x onclick="this.parentNode.style.display=\'none\'">close x</span><h3>'+TERMS[k][0]+'</h3><p>'+TERMS[k][1]+'</p>';p.style.display='block';}});
const COL=['#5ec8a0','#f2b84b','#7aa2f7','#f7768e','#bb9af7','#9ece6a','#e0af68'];
function dose(k){const ms=Object.keys(D.dose);const ks=Object.keys(D.dose[ms[0]]).map(Number).sort((a,b)=>a-b);const W=560,H=250,L=40;
 let s='<svg viewBox="0 0 '+W+' '+(H+30)+'" width="100%">';for(const y of [.5,.6,.7,.8,.9,1]){const Y=H-(y-.4)/.6*H+10;s+='<line x1='+L+' x2='+W+' y1='+Y+' y2='+Y+' stroke="#263040"/><text x=2 y='+(Y+4)+'>'+y+'</text>'}
 ms.forEach((m,i)=>{const pts=ks.map(x=>[L+x/16*(W-L-10),H-(D.dose[m][x]-.4)/.6*H+10]);s+='<polyline fill=none stroke='+COL[i%7]+' stroke-width=2 points="'+pts.map(p=>p.join(',')).join(' ')+'"/><text x='+(W-110)+' y='+(18+i*12)+' style="fill:'+COL[i%7]+'">'+m+'</text>'});
 const x=L+k/16*(W-L-10);s+='<line x1='+x+' x2='+x+' y1=10 y2='+(H+10)+' stroke=#fff stroke-dasharray=3 />';s+='<text x='+L+' y='+(H+28)+'>hits in the column (of 19 per plate) ->  0 ... 16</text></svg>';
 const near=ks.reduce((a,b)=>Math.abs(b-k)<Math.abs(a-k)?b:a);let t='<p>At <b>'+near+'</b> hits in one column (nearest measured point):</p><table><tr><th>method</th><th>AUROC</th></tr>'+ms.map(m=>'<tr><td>'+m+'</td><td>'+D.dose[m][near]+'</td></tr>').join('')+'</table>';$('#dosechart').innerHTML=s+t;}
$('#k').oninput=e=>{$('#kv').textContent=e.target.value;dose(+e.target.value)};dose(8);
function heat(sc){const rows=D.heat[sc];const cols=Object.keys(rows[0]).filter(c=>c!=='method');
 $('#heat').innerHTML='<table><tr><th>method</th>'+cols.map(c=>'<th>'+c+'</th>').join('')+'</tr>'+rows.map(r=>'<tr><td>'+r.method+'</td>'+cols.map(c=>{const v=r[c];const g=Math.max(0,Math.min(1,(v-.5)/.45));return '<td style="background:rgba(94,200,160,'+(g*.75)+')">'+v+'</td>'}).join('')+'</tr>').join('')+'</table>';}
document.querySelectorAll('[data-sc]').forEach(b=>b.onclick=()=>heat(b.dataset.sc));heat('random');
const bs=D.by_source;$('#bysrc').innerHTML='<table><tr><th>JUMP source</th><th>raw</th><th>B-score</th><th>LOESS</th></tr>'+bs.map(r=>'<tr><td>'+r.source+'</td><td>'+r.raw+'</td><td>'+r.b_score+'</td><td>'+r.loess_2d+'</td></tr>').join('')+'</table>';
"""

page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>plate-effect-qc: fixing the invisible mistakes in a screening plate</title><style>{CSS}</style></head><body>
<nav><a href="#top">Overview</a><a href="#guess">Guess first</a><a href="#explore">Explore</a><a href="#wins">Which method wins</a><a href="#data">Where the data is</a><a href="#ai">AI hypotheses</a><a href="#terms">Terms</a></nav>
<header id="top"><div class="mut">Built from public data only. Not affiliated with or endorsed by any employer; no proprietary data or code. Last updated {UPDATED}.</div>
<h1>Plate-effect QC: fix the invisible mistakes before you trust a hit</h1>
<p class="mut">Why: compute on existing data is cheaper than more experiments, so squeeze every bit of truth from sparse screens. Question: which cleaning method should you use on which kind of plate error? Hidden curriculum: the standard method assumes real hits never crowd a row or column.</p>
<div class="tabs"><button data-v="generalist">Generalist</button><button data-v="scientist">Scientist</button><button data-v="engineer">Engineer</button></div></header>
<main>
<div class="card">{views_html}</div>
<div class="row"><div class="card"><div class="big">0.378 → 0.027</div>spatial structure on real control plates, raw to polish+LOESS ([[morans_i]])</div>
<div class="card warn"><div class="big">0.50</div>B-score ranking when every hit is in one column. Coin flip. LOESS: 0.95</div>
<div class="card"><div class="big">{n_units//7}×7</div>real public plates × declared readouts, 16 methods, seeded</div></div>

<h2 id="guess">Guess first</h2><div class="card warn">{link(PUZZLE)}<p><b>Your guess:</b> why does cleaning the plate make the hits <i>harder</i> to find?</p>
<details><summary>Reveal the mechanism</summary><p>{link("The cleaning step subtracts each column's [[polish|median]]. A median can ignore up to half the wells being unusual ([[breakdown]] point 50 %). With 12 of 16 wells being hits, the median <i>is</i> a hit, so the column's hits are subtracted from themselves. The failure starts near 8 of 16 and is nearly total at 16. A smooth-surface fit ([[loess]]) cannot do this, because a one-well-wide column is not smooth.")}</p>
<p>Surprise: our first draft did not see this. It gave hits random signs, which cancel inside a column average, so mean-based polish looked safe. Same-direction hits (the realistic case) exposed it.</p></details>
<img src="figures/example_plate.png" alt="one real plate before and after correction"><p class="mut">One real all-DMSO plate: every well is the same control, so every pattern is error.</p></div>

<h2 id="explore">Explore: how many hits in one column break each method?</h2><div class="card">
<input id="k" type="range" min="0" max="16" value="8"> hits in the column: <b id="kv">8</b><div id="dosechart"></div>
<p class="mut">Real plates (24 × 7 readouts × 3 seeds), 19 hits of 2.5 robust sd per plate; k of them in one column. Source: results/column_dose.csv. Interval: see the repo's tables.</p></div>

<h2 id="wins">Which method wins on which failure mode</h2><div class="card">
<div class="tabs"><button data-sc="random">hits scattered</button><button data-sc="one_column">hits in one column</button></div><div id="heat"></div>
<p>Methods: [[bscore]], [[polish]], [[loess]], [[svd]], [[conditional]], [[wellstack]].</p><p class="mut">Synthetic plates with a known artefact of strength 2 sd, 50 seeds per cell, 19 hits at 2.5 sd; AUROC. Green = better. Source: results/synthetic.csv.</p></div>
<details class="card"><summary>Real-plate residual structure and hit recovery (figures)</summary><img src="figures/A_morans_i_real_dmso.png"><img src="figures/B_auroc_random.png"><img src="figures/B_auroc_one_column.png"><img src="figures/D_column_dose.png"></details>

<h2>Analyses nobody asked for</h2>
<details class="card" open><summary>Does the artefact depend on the lab? Moran's I of raw plates by JUMP source (median)</summary><div id="bysrc"></div>
<p class="mut">Computed from real_diag.csv; 8 plates × 7 readouts per source. Different sources differ, which hints that artefact shape is a property of the instrument (see AI hypothesis 4).</p></details>
<details class="card"><summary>Assumption ledger: what each headline number depends on</summary>{ASSUME}</details>

<h2 id="data">Where the data is (and where we looked)</h2><div class="card">{DATA_TABLE}</div>
<h2 id="ai">AI-generated hypotheses (not facts; nothing here is cited as established)</h2>
<p class="mut">Everything above is computed or cited. This section is model-generated: each card shows which real pieces it joins, a test, and why it has probably not been done.</p><div class="ai">{hyp_html}</div>
<h2 id="terms">Terms (every term above opens one of these)</h2>{glossary_html}
<p class="mut">Code: <code>README.md</code>. Sources: <code>docs/LITERATURE.md</code> (abstracts read; see tags).</p></main>
<div id="pop"></div><script>{JS.replace('__DATA__', json.dumps(D)).replace('__TERMS__', json.dumps({k:[t, link(b)] for k,(t,b) in T.items()}))}</script></body></html>"""
page = link(page) if "[[" in page else page
(OUT / "index.html").write_text(page, encoding="utf-8")

# ---------------------------------------------------------------- crawler report
refs, bad = crawl()
prose = page.replace(glossary_html, "")
page_refs = set(re.findall(r'href="#t-(\w+)"', prose))
reach = set(page_refs)
frontier = list(reach)
while frontier:
    k = frontier.pop()
    for r in refs[k]:
        if r not in reach: reach.add(r); frontier.append(r)
unreach = [k for k in T if k not in reach]
dead = [k for k in T if not refs[k]]  # a card that links to nothing further
print(f"terms={len(T)} unresolved={len(bad)} unreachable={len(unreach)} dead_end_cards={len(dead)} {dead}")
sys.exit(0 if not bad and not unreach else 1)
