"""Recreate Figure 2 and the theoretical examples in Tables S9, S16 and S21.

Run: python model.py --out results/model
Requires Python 3.9+ and NumPy. No external input, browser or network is needed.
Open Figure_2_Interactive.html in a local browser to explore the calculated grid.

Probabilities and half-spreads are fractions internally. A column labelled pct
uses percent, and a column labelled pp uses percentage points. GS and GP denote
the gains G_S and G_P. Gains, bounds and H are hits per 10,000 eligible visits.
The shortfall and replacement columns are counts per block.
"""

import argparse
import csv
import json
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def csv_file(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        write = csv.writer(stream, lineterminator="\n")
        write.writerow(header)
        write.writerows(rows)


def solve(n, k, law, verify=False):
    """Bellman recursion for many independent parameter settings in parallel.

    law lists (score, probability) pairs, either scalars or column vectors.
    The first axis indexes (p, d) settings, the second the number of slots.
    The optional forward pass computes hits by tracking the probability of
    reaching each balance under precisely the cutoff policy used here.
    """
    count = len(law[0][1])
    value = np.zeros((count, k + 1))
    if verify:
        thresholds = np.empty((n, count, k))
    for r in range(n):
        tau = value[:, 1:] - value[:, :-1]
        if verify:
            thresholds[r] = tau
        extra = np.zeros_like(tau)
        for score, probability in law:
            extra += probability * np.maximum(score - tau, 0.0)
        value[:, 1:] += extra
    units = 10000.0 / n
    total = value[:, k] * units
    if not verify:
        return total, None
    state = np.zeros_like(value)
    state[:, k] = 1.0
    hits = np.zeros(count)
    for tau in thresholds[::-1]:
        accepted = np.zeros_like(tau)
        payoff = np.zeros_like(tau)
        for score, probability in law:
            # Strict comparison implements rejection on a tie.
            mass = probability * (score > tau)
            accepted += mass
            payoff += mass * score
        hits += np.sum(state[:, 1:] * payoff, axis=1)
        flow = state[:, 1:] * accepted
        state[:, 1:] -= flow
        state[:, :-1] += flow
    np.testing.assert_allclose(state.sum(axis=1), 1.0, atol=2e-11, rtol=0)
    np.testing.assert_allclose(hits * units, total, atol=1e-8, rtol=0)
    return total, hits * units


def gains(p, d, verify=False):
    """Return G_S, G_P, H and (optionally) H from the forward check."""
    p = np.asarray(p, dtype=float).reshape(-1, 1)
    d = np.asarray(d, dtype=float).reshape(-1, 1)
    coarse = [(0.005, 0.60 - p), (0.05, 0.40), (0.15, p)]
    refined = [(0.005, 0.60 - p), (0.02, 0.20), (0.08, 0.20),
               (0.15 - d, p / 2), (0.15 + d, p / 2)]
    estimates, checks = [], []
    for n, k in [(10, 1), (200, 20)]:
        vo, fo = solve(n, k, coarse, verify)
        va, fa = solve(n, k, refined, verify)
        estimates.append(va - vo)
        if verify:
            checks.append(fa - fo)
    gs, gp = estimates
    require(min(gs.min(), gp.min()) >= -1e-9, "Negative information value.")
    return gs, gp, gp - gs, (checks[1] - checks[0] if verify else None)


def model_grid():
    # 251 values of p at 0.05 percentage point intervals and 121 values
    # of d at 0.025 percentage point intervals, including both endpoints.
    p = np.arange(50, 301, dtype=float) / 2000
    d = np.arange(121, dtype=float) / 4000
    shape = (len(d), len(p))
    pp, dd = np.meshgrid(p, d)
    grid = np.empty((pp.size, 4))
    # Chunk the forward verification so that memory does not scale with
    # the number of points on the surface.
    for first in range(0, pp.size, 4 * len(p)):
        s = slice(first, first + 4 * len(p))
        grid[s] = np.column_stack(gains(pp.ravel()[s], dd.ravel()[s], True))
    error = np.max(np.abs(grid[:, 2] - grid[:, 3]))
    require(error < 1e-8, "Forward and backward estimates diverge.")
    print("Figure 2: %d points. Maximum |H(backward) - H(forward)| = %.3g."
          % (pp.size, error))
    return p, d, grid[:, :3].reshape(*shape, 3)


def boundaries(p, d, h):
    """Bracket sign changes in each row, then bisect the model itself."""
    row, col = np.where(h[:, :-1] * h[:, 1:] < 0)
    require(np.min(np.abs(h)) > 1e-10, "Check roots at exact grid points.")
    count = np.bincount(row, minlength=len(d))
    require(np.all((count >= 1) & (count <= 2)), "Unexpected root count.")
    left, right = p[col].copy(), p[col + 1].copy()
    positive = h[row, col] > 0
    for _ in range(37):
        mid = (left + right) / 2
        same = (gains(mid, d[row])[2] > 0) == positive
        left = np.where(same, mid, left)
        right = np.where(same, right, mid)
    roots = (left + right) / 2
    require(np.max(np.abs(gains(roots, d[row], True)[3])) < 1e-8,
            "A root failed the forward calculation.")
    by_row = [[] for _ in d]
    for i, root in zip(row, roots):
        by_row[i].append(float(root * 100))
    return by_row


def exact(n, k, p_pct, d_pp):
    """Integer arithmetic for the published examples in S5, S10 and S14.

    Scores are in thousandths. The five joint atom masses have denominator
    200. After r visits a value is stored as an integer with denominator
    1000 * 200**r. This preserves exact comparisons at the cutoff.
    """
    if not (isinstance(p_pct, int) and isinstance(d_pp, int)):
        raise TypeError("The exact examples use integer percentages.")
    weights = [120 - 2 * p_pct, 40, 40, p_pct, p_pct]
    o = [5, 50, 50, 150, 150]
    a = [5, 20, 80, 150 - 10 * d_pp, 150 + 10 * d_pp]
    vo, va, f = ([0] * (k + 1) for _ in range(3))
    denominator = 1
    transition = []
    for r in range(n):
        moves = [(0, 0)] * (k + 1)
        for b in range(k, 0, -1):
            to = vo[b] - vo[b - 1]
            ta = va[b] - va[b - 1]
            inc_o = inc_a = prob = payoff = 0
            for x, y, weight in zip(o, a, weights):
                inc_o += weight * max(x * denominator - to, 0)
                inc_a += weight * max(y * denominator - ta, 0)
                if y * denominator > to:
                    prob += weight
                    payoff += weight * y
            vo[b] = 200 * vo[b] + inc_o
            va[b] = 200 * va[b] + inc_a
            f[b] = ((200 - prob) * f[b] + prob * f[b - 1]
                    + payoff * denominator)
            moves[b] = prob, payoff
            require(vo[b] <= f[b] <= va[b], "Failed 0 <= L <= W.")
        transition.append(moves)
        denominator *= 200
    # F uses the richer score at the coarse cutoff with realized balances.
    state, forward = [0] * k + [1], 0
    for moves in reversed(transition):
        nxt, gain = [0] * (k + 1), 0
        for b, mass in enumerate(state):
            prob, payoff = moves[b]
            gain += mass * payoff
            nxt[b] += mass * (200 - prob)
            if b:
                nxt[b - 1] += mass * prob
        state, forward = nxt, forward * 200 + gain
    require(sum(state) == denominator and forward == f[k],
            "Exact forward verification of F failed.")
    sf = repl = 0
    for i in range(n + 1):
        mass = comb(n, i) * p_pct ** i * (100 - p_pct) ** (n - i)
        sf += mass * max(k - i, 0)
        repl += mass * min(k, max(i - k, 0))
    shortfall = Fraction(sf, 100 ** n)
    replacements = Fraction(repl, 100 ** n)
    # u - ell = 0.075. The heterogeneous tier has width 2*d.
    upper = (750 * shortfall + 200 * d_pp * replacements) / n
    lower = Fraction(10 * (f[k] - vo[k]), n * denominator)
    value = Fraction(10 * (va[k] - vo[k]), n * denominator)
    require(lower <= value <= upper, "Failed the information bounds.")
    return shortfall, replacements, lower, value, upper


def examples(out, grid):
    """Reconstruct and check the SI values before formatting the CSV files."""
    s9, s16, s21 = [], [], []
    for d in (0, 3):
        for p in (5, 15):
            g = exact(10, 1, p, d)[3]
            for n in ([10, 50, 200] if d == 0 else [200]):
                sf, repl, lower, value, upper = exact(n, n // 10, p, d)
                if d == 0:
                    limit = max(3 * (10 - p), 0)
                    s9.append([p, n, n // 10, sf, upper, value, limit])
            if d == 0:
                s16.append([p, g, lower, value, upper, lower - g, upper - g])
            s21.append([d, p, sf, repl, g, value, value - g])
            np.testing.assert_allclose(
                grid[d * 40, p * 20 - 50],
                [float(g), float(value), float(value - g)], atol=1e-8, rtol=0)
    # Published values are checks only. All CSV values are independently computed.
    np.testing.assert_allclose(
        [[float(x) for x in row[3:6]] for row in s9],
        [[0.5987, 44.9053, 10.8529], [2.5537, 38.3055, 12.9098],
         [10.0019, 37.5073, 14.3146], [0.1969, 14.7656, 2.1447],
         [0.1755, 2.6331, 0.5539], [0.0313, 0.1173, 0.0292]],
        atol=0.00005, rtol=0)
    np.testing.assert_allclose(
        [[float(x) for x in row[1:]] for row in s16],
        [[10.8529, 11.0211, 14.3146, 37.5073, 0.1683, 26.6544],
         [2.1447, 0.0166, 0.0292, 0.1173, -2.1280, -2.0274]],
        atol=0.00005, rtol=0)
    np.testing.assert_allclose(
        [[float(x) for x in row[4:]] for row in s21],
        [[10.8529, 14.3146, 3.4617], [2.1447, 0.0292, -2.1154],
         [10.8529, 14.3159, 3.4630], [2.4848, 11.3784, 8.8937]],
        atol=0.00005, rtol=0)
    for filename, header, rows in [
        ("Table_S9.csv", "p_pct,n,k,shortfall,upper,exact,limit", s9),
        ("Table_S16.csv", "p_pct,g,pool_lower,pool_exact,pool_upper,"
         "lower_change,upper_change", s16),
        ("Table_S21.csv", "d_pp,p_pct,shortfall,replacements,GS,GP,H", s21)
    ]:
        csv_file(out / filename, header.split(","),
                 [[format(float(x), ".12g") for x in row] for row in rows])
    print("Tables S9, S16 and S21: exact checks passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    p, d, grid = model_grid()
    h = grid[:, :, 2]
    roots = boundaries(p, d, h)
    np.testing.assert_allclose(h[0, [0, 50, 250]], [4.84, 3.46, -2.12],
                               atol=0.005, rtol=0)
    np.testing.assert_allclose(h[-1, [50, 150, 250]], [3.46, -1.47, 8.89],
                               atol=0.005, rtol=0)
    np.testing.assert_allclose(roots[60], [7.38, 13.12], atol=0.005, rtol=0)
    print("At d = 1.5 pp, H = 0 at p = %.8f%% and %.8f%%." % tuple(roots[60]))
    examples(out, grid)
    csv_file(out / "model.csv", ["p_pct", "d_pp", "GS", "GP", "H"],
             ([format(100 * x, ".5g"), format(100 * t, ".5g"),
               *[format(v, ".12g") for v in grid[j, i]]]
              for j, t in enumerate(d) for i, x in enumerate(p)))
    csv_file(out / "roots.csv", ["d_pp", "first_root_pct", "second_root_pct"],
             ([format(100 * t, ".5g"), *[format(v, ".12g") for v in row],
               *([""] if len(row) == 1 else [])]
              for t, row in zip(d, roots)))
    # Only the visual rendering is rounded. The CSV files retain 12 significant digits.
    curves = [[round(float(v), 9) for v in line] for line in h]
    zeros = [[round(float(v), 9) for v in line] + [None] * (2 - len(line))
             for line in roots]
    html = HTML.replace("__Z__", json.dumps(curves, separators=(",", ":")))
    html = html.replace("__ROOTS__", json.dumps(zeros, separators=(",", ":")))
    gs = [[round(float(v), 9) for v in line] for line in grid[:, :, 0]]
    html = html.replace("__GS__", json.dumps(gs, separators=(",", ":")))
    (out / "Figure_2_Interactive.html").write_text(html, encoding="utf-8")
    print("Wrote model grid, zero crossings, SI tables and interactive Figure 2.")


HTML = r"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="Interactive Figure 2 for Quota Pooling and the Value of Item History in Customer Screening. All calculations are stored in this offline file.">
<title>Figure 2. Complementarity between item history and quota pooling</title>
<style>
*{box-sizing:border-box}body{--n:#192e41;--t:#006961;--l:#d9e0e4;--m:#526878;--v:#765492;margin:0;color:var(--n);font:15px/1.62 Arial,sans-serif}main{max-width:1240px;margin:auto;padding:19px 3vw 40px}nav{display:flex;align-items:center;justify-content:space-between;color:var(--t);font:bold 12px/1.4 Arial;letter-spacing:1.6px;padding-bottom:14px;border-bottom:1.6px solid var(--t)}button{font:inherit;letter-spacing:0;background:white;border:1px solid var(--l);border-radius:5px;cursor:pointer;color:var(--n);padding:6px 13px}button:hover{background:#edf5f4}button.on{background:var(--t);color:white;border-color:var(--t)}h1{font-size:clamp(22px,2.4vw,33px);margin:23px 0 4px;line-height:1.32}h2{font-size:18px;margin:0 0 8px}p{margin:5px 0 9px;color:var(--m)}.legend{display:flex;flex-wrap:wrap;gap:9px 26px;margin-top:10px;font-size:14px}.legend i{display:inline-block;width:21px;height:4px;vertical-align:middle;border-radius:1px;margin-right:7px}.row{display:grid;grid-template-columns:1fr 1fr;gap:30px;align-items:start;border-top:1px solid var(--l);padding-top:18px;margin-top:20px}.top{display:grid;grid-template-columns:minmax(0,2.25fr) minmax(290px,1fr);align-items:center;gap:18px;margin-top:15px}.controls{padding:3px 5px 6px 23px;border-left:1px solid var(--l)}.controls label{display:flex;justify-content:space-between;align-items:center;font-size:14px}b{color:var(--t)}output{font-weight:bold;color:var(--v);font-variant-numeric:tabular-nums}input{width:100%;margin:6px 0 13px;accent-color:var(--t);cursor:ew-resize}canvas{display:block;width:100%;height:auto;touch-action:none;cursor:crosshair}#scene{cursor:grab}#scene:active{cursor:grabbing}#info{font-size:14px;line-height:1.65;min-height:72px}#status{font-size:18px;font-weight:bold}.picks{display:flex;flex-wrap:wrap;gap:8px;margin:20px 0}small{font-size:13px;color:var(--m)}.tip{background:#f1f7f6;border-left:3px solid var(--t);padding:12px 14px;margin:16px 0 8px}#gallery img{display:block;width:100%;margin:16px 0;cursor:zoom-in}dialog{width:min(96vw,1500px);max-height:96vh;border:0;padding:10px}dialog::backdrop{background:#142b3fd4}dialog img{width:100%}dialog button{position:sticky;top:0;float:right}.preset{display:flex;gap:7px;align-items:center;margin:9px 0}.preset button{font-size:13px;padding:3px 9px}.preset button:last-child{margin-left:auto}#intro{font-size:14px}.sub{font-size:14px}footer{margin-top:26px;border-top:1px solid var(--l);padding-top:12px;color:var(--m);font-size:13px}
@media(max-width:800px){.row,.top{grid-template-columns:1fr;gap:14px}nav{flex-wrap:wrap;gap:12px}.controls{border-left:none;padding:0}.legend{font-size:12px;gap:8px 14px}#info{min-height:0}main{padding:12px 4vw}.top{margin-top:3px}}
.preset button.on{background:#765492;border-color:#765492} #info{min-height:68px} 
.paper{font:italic 16px/1.4 Georgia,serif;color:var(--m);margin:16px 0 2px}
h1{margin-top:6px}
.readout{background:#f3f7f8;padding:8px 10px;margin:4px 0 6px}
#status,#gains{font-variant-numeric:tabular-nums}
#gains{display:flex;gap:12px;color:var(--n);font-size:14px}
#info{min-height:73px;line-height:1.5}
.controls label{display:block}.controls output{float:right}
.preset{flex-wrap:wrap}.preset button{padding:5px 9px}
#intro,footer p{line-height:1.55}
input:focus-visible,button:focus-visible{outline:2px solid var(--v);outline-offset:2px}
@media (max-width:800px){#info{min-height:0}.readout{padding:8px}.paper{font-size:14px}.preset button{padding:7px 9px}.controls label{margin-top:2px}}
@media print{nav{letter-spacing:.8px}.paper{font-size:11px}h1{font-size:18px}.top,.row{grid-template-columns:1fr 1fr;gap:15px}label,input,.preset,small{display:none!important}.controls{font-size:12px}main{padding:0}.tip,#intro,#info,h2,footer p{font-size:11px}canvas{break-inside:avoid}}
</style>
</head><body>
<main>
<nav><span>SUPPORTING INFORMATION &nbsp; / &nbsp; INTERACTIVE FIGURE 2</span><span>QUOTA RATE &nbsp; 10%</span></nav>
<p class="paper">Quota Pooling and the Value of Item History in Customer Screening</p>
<h1>Complementarity between item history and quota pooling</h1>
<p id="intro">Each point gives the gain from item history under pooling less the gain under short expiry, <i>H = G</i><sub>P</sub> − <i>G</i><sub>S</sub>, in hits per 10,000 eligible visits. Positive values indicate that pooling raises the value of history.</p>
<div class="legend"><span><i style="background:#006961"></i>Complements &nbsp; <em>H</em> &gt; 0</span><span><i style="background:#c96332"></i>Substitutes &nbsp; <em>H</em> &lt; 0</span><span><i style="background:#192e41"></i>Boundary &nbsp; <em>H</em> = 0</span><span><i style="background:#765492"></i>Selected slice</span></div>
<div class="top"><div><canvas id="scene" width="1580" height="860" aria-label="Model surface for H. Drag to rotate the view."></canvas></div>
<div class="controls"><h2>Explore the model</h2>
<label for="d">Top-group half-spread, <em>d</em> <output id="ds"></output></label><input id="d" type="range" min="0" max="120" value="60">
<label for="p">Top-group share, <em>p</em> <output id="ps"></output></label><input id="p" type="range" min="0" max="250" value="150">
<label for="yaw">Rotation <output id="ys"></output></label><input id="yaw" type="range" min="-65" max="65" value="26">
<label for="tilt">Elevation <output id="ts"></output></label><input id="tilt" type="range" min="9" max="65" value="26">
<div class="readout"><div id="status" aria-live="polite"></div><div id="gains"></div></div><div id="info"></div><div class="preset"><button data-v="0">d = 0</button><button data-v="60">d = 1.5</button><button data-v="120">d = 3</button><button id="reset">Reset</button></div></div></div>
<div class="row"><div><h2>(a) Complementarity by top-group share</h2><canvas id="slice" width="1110" height="628" aria-label="H at the selected half-spread and at d = 0 and d = 3 percentage points"></canvas></div>
<div><h2>(b) Complementarity and substitution</h2><canvas id="map" width="1110" height="628" aria-label="A map of H by top-group share and half-spread"></canvas></div></div>
<div class="tip" id="example"></div>
<small>Drag the surface or use the rotation and elevation controls. Select a point in (a) to change <i>p</i> or in (b) to change both <i>p</i> and <i>d</i>. In each panel, the dashed vertical line marks the 10% quota. The black curves in (b) mark the zero crossings within the displayed range. The horizontal scale runs from 2.5% to 15%.</small>
<footer><p><b>Model assumptions.</b> The three groups have purchase probabilities of 0.5%, 5% and 15% and shares of 0.60 − <i>p</i>, 0.40 and <i>p</i>. Item history splits the middle group equally into 2% and 8% types and the top group equally into 15% ± <i>d</i> types. The half-spread <i>d</i> is in percentage points (pp). Short expiry releases one slot per ten eligible visits. Pooling releases twenty slots at the start of a block of 200 eligible visits. The 30,371 points are theoretical values from the recursion in Section 2.3. The zero crossings apply to this example. Colors and slopes between grid points are interpolated for display.</p><p><b>Reading the figure.</b> The default slice matches Figure 2 of the article. The term <i>p</i> describes the modeled top group, not the observed share used in Figure 4. These are model calculations with no sampling intervals. Values are rounded separately.</p><p><b>Supporting calculations.</b> Sections S5, S10 and S14 give the bounds in Tables S9, S16 and S21. The file <code>model.py</code> regenerates this figure, <code>model.csv</code> and <code>roots.csv</code> from the stated probabilities.</p></footer>
</main><script>
const Z=__Z__,roots=__ROOTS__,Gshort=__GS__;
const $=s=>document.getElementById(s),T='#006961',N='#192E41',O='#c96332',B='#7895a5',V='#765492',G='#d9e0e4';
let j=60,i=150,theta=26,phi=26;
const fmt=(a,n=2)=>a.toFixed(n).replace('-','−'), px=k=>2.5+.05*k, get=(c)=>{let t=$(c).getContext('2d');t.setTransform(2,0,0,2,0,0);t.clearRect(0,0,900,500);return t};
function line(c,path,co=N,w=1,dash=[]){c.beginPath();c.setLineDash(dash);path.forEach(([x,y],k)=>k?c.lineTo(x,y):c.moveTo(x,y));c.strokeStyle=co;c.lineWidth=w;c.stroke();c.setLineDash([])}
function dot(c,x,y,co,r=4){c.fillStyle=co;c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fill();c.strokeStyle='white';c.lineWidth=1.3;c.stroke()}
function text(c,x,y,s,co=N,al='center',font='14px Arial'){c.fillStyle=co;c.font=font;c.textAlign=al;c.textBaseline='middle';c.fillText(s,x,y)}
function color(h){let f=h<0?Math.min(1,-h/3):Math.pow(Math.min(1,h/9),.72);return 'rgb('+[249,247,238].map((a,l)=>Math.round(a+( (h<0?[201,99,50]:[0,105,97])[l]-a)*f)).join(',')+')'}
const slab=document.createElement('canvas');slab.width=251;slab.height=121;const g=slab.getContext('2d');for(let a=0;a<=120;a++)for(let b=0;b<=250;b++){g.fillStyle=color(Z[a][b]);g.fillRect(b,120-a,1,1)}
function surface(){
 const c=get('scene'),h=theta*Math.PI/180,t=phi*Math.PI/180,ca=Math.cos(h),sa=Math.sin(h),ce=Math.cos(t),se=Math.sin(t);
 const scale=Math.min(661/(534*ca+288*Math.abs(sa)),345/((534*Math.abs(sa)+288*ca)*se+225*ce));
 function pr(x,y,z){let a=(x/250-.5)*534,b=(y/120-.5)*288;return [395+scale*(a*ca+b*sa),202+scale*((a*sa-b*ca)*se-(z-3)*18.75*ce)]}
 const back=sa>0?0:250,front=250-back;
 for(let z=-3;z<=9;z+=3){line(c,[pr(back,0,z),pr(back,120,z),pr(front,120,z)],G);let [x,y]=pr(back,0,z);text(c,x+(sa>0?-16:16),y,z)}
 for(let k=0;k<=250;k+=50){line(c,[pr(k,0,-3),pr(k,120,-3),pr(k,120,9)],G);let [x,y]=pr(k,0,-3);text(c,x-21*sa,y+19,px(k)+'%')}
 for(let k=0;k<=120;k+=40){line(c,[pr(back,k,9),pr(back,k,-3),pr(front,k,-3)],G);let [x,y]=pr(front,k,-3);if(k)text(c,x+(sa>0?19:-19),y,k/40)}
 let la=pr(back,0,9),lb=pr(125,0,-3),lc=pr(front,67,-3);
 text(c,la[0],Math.max(10,la[1]-18),'H',N,'center','bold italic 17px Arial');text(c,lb[0]-56*sa,Math.min(420,lb[1]+18+26*ca),'p  (%)',N,'center','italic 16px Arial');text(c,Math.min(752,Math.max(38,lc[0]+(sa>0?82:-82))),lc[1],'d (pp)',N,'center','italic 16px Arial')
 let cell=[];
 for(let y=0;y<120;y+=3)for(let x=0;x<250;x+=5){
 let poly=[[x,y],[x+5,y],[x+5,y+3],[x,y+3]],p=poly.map(([k,l])=>pr(k,l,Z[l][k])),col=color(poly.reduce((v,[k,l])=>v+Z[l][k],0)/4);
 cell.push([x*2.136*sa-y*2.4*ca,p,col,x,y])}
 cell.sort((a,b)=>a[0]-b[0]);for(let [ord,v,col,x,y] of cell){c.beginPath();v.forEach(([a,b],k)=>k?c.lineTo(a,b):c.moveTo(a,b));c.closePath();c.fillStyle=col;c.fill();c.strokeStyle=col;c.lineWidth=.85;c.stroke();if(x%25===0)line(c,[v[0],v[3]],'rgba(25,46,65,.26)',.7);if(y%12===0)line(c,[v[0],v[1]],'rgba(25,46,65,.26)',.7)}
 for(let k=0;k<2;k++)line(c,roots.map((r,a)=>r[k]==null?null:pr((r[k]-2.5)*20,a,0)).filter(Boolean),N,2.35);
 let l=Z[j].map((v,a)=>pr(a,j,v));line(c,l,'#fff',4.1);line(c,l,V,2.6);dot(c,...l[i],V,6)
}
function flat(map){
 let c=get(map?'map':'slice'),x=k=>58+466*k/250,y=k=>255-219*(map?k/120:(k+3)/12);
 if(map)c.drawImage(slab,58,36,466,219);
 text(c,9,13,map?'Top-group half-spread, d (pp)':'H (hits per 10,000 eligible visits)',N,'left','14px Arial');
 for(let k=0;k<=250;k+=50){text(c,x(k),273,px(k)+'%');if(k===150)line(c,[[x(k),36],[x(k),255]],'#516578',1.1,[4,4])}
 for(let v of (map?[0,20,40,60,80,100,120]:[-3,0,3,6,9])){text(c,43,y(v),map?v/40:v,N,'right');if(!map)line(c,[[58,y(v)],[524,y(v)]],v===0?N:G,1)}
 line(c,[[58,36],[58,255],[524,255]],N);
 text(c,287,300,'Top-group share, p',N,'center','14px Arial');
 if(map){
  for(let k=0;k<2;k++)line(c,roots.map((r,a)=>r[k]==null?null:[x((r[k]-2.5)*20),y(a)]).filter(Boolean),N,2.3)
  line(c,[[58,y(j)],[524,y(j)]],V,2.2,[4,3]);
  for(let r of roots[j])if(r!=null)dot(c,x((r-2.5)*20),y(j),V,4.5)
  text(c,135,Math.abs(y(j)-86)<12?112:86,'H > 0',N,'center','bold 16px Arial');text(c,387,Math.abs(y(j)-206)<12?229:206,'H < 0',N,'center','bold 16px Arial');
  dot(c,x(i),y(j),V,6)
 }else{
  for(let [a,col,patt] of [[0,O,[7,4]],[120,T,[]],[j,V,[3,2]]])line(c,Z[a].map((v,k)=>[x(k),y(v)]),col,2.6,patt)
  line(c,[[x(i),36],[x(i),255]],V,1,[2,3]);dot(c,x(i),y(Z[j][i]),V,5.4)
  text(c,461,46,'d = 3',T,'center','bold 14px Arial');text(c,485,217,'d = 0',O,'center','bold 14px Arial')
  text(c,520,13,'Selected d = '+(j/40).toFixed(3)+' pp',V,'right')
 }
}
function draw(){
 j=+$('d').value;i=+$('p').value;theta=+$('yaw').value;phi=+$('tilt').value;
 let H=Z[j][i],d=j/40,rs=roots[j].filter(n=>n!=null).map(v=>fmt(v)+'%').join(' and ');
 $('ds').textContent=fmt(d,3)+' pp';$('ps').textContent=fmt(px(i))+'%';$('ys').textContent=theta+'°';$('ts').textContent=phi+'°';
 $('status').textContent='H = '+fmt(H,3)+'   ·   '+(H>0?'Complements':H<0?'Substitutes':'Boundary');$('status').style.color=H<0?O:T;
 $('gains').textContent='Short expiry '+fmt(Gshort[j][i],3)+'   /   Pooling '+fmt(Gshort[j][i]+H,3);
 $('info').textContent='Top-group purchase probabilities are '+fmt(15-d,3)+'% and '+fmt(15+d,3)+'%. On this slice, H crosses zero at p ≈ '+rs+'.';
 $('example').textContent='At d = '+fmt(d,3)+' pp, H equals '+[50,150,250].map(k=>fmt(Z[j][k],3)).join(', ').replace(/, ([^,]+)$/,' and $1')+' when p is 5%, 10% and 15%, respectively.';
 for(let btn of document.querySelectorAll('[data-v]')){let on=Number(btn.dataset.v)===j;btn.classList.toggle('on',on);btn.setAttribute('aria-pressed',on)}
 $('p').setAttribute('aria-valuetext',$('ps').textContent);$('d').setAttribute('aria-valuetext',$('ds').textContent);
 surface();flat(true);flat(false)
}
for(let a of document.querySelectorAll('input'))a.oninput=draw;
for(let btn of document.querySelectorAll('[data-v]'))btn.onclick=()=>{$('d').value=btn.dataset.v;draw()};
$('reset').onclick=()=>{['d','p','yaw','tilt'].forEach((k,n)=>$(k).value=[60,150,26,26][n]);draw()};
let start;
$('scene').onpointerdown=e=>{start=[e.clientX,e.clientY,theta,phi];$('scene').setPointerCapture(e.pointerId)};
$('scene').onpointermove=e=>{if(!start)return;$('yaw').value=start[2]+(e.clientX-start[0])*.28;$('tilt').value=start[3]+(e.clientY-start[1])*.27;draw()};
$('scene').onlostpointercapture=()=>start=null;
for(let name of ['map','slice']){$(name).onpointerdown=e=>{$(name).setPointerCapture(e.pointerId);selectPoint(e,name)};$(name).onpointermove=e=>{if($(name).hasPointerCapture(e.pointerId))selectPoint(e,name)}}
function selectPoint(e,k){let b=$(k).getBoundingClientRect();$('p').value=Math.round(((e.clientX-b.x)/b.width*555-58)*250/466);if(k==='map')$('d').value=Math.round((255-(e.clientY-b.y)/b.height*314)*120/219);draw()}
draw();</script></body></html>"""

if __name__ == "__main__":
    main()

