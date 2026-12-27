#!/usr/bin/env python3
"""v4.3 Pre-Registration PDF generator. Reads only the pre-freeze closure (G0), the exploratory pilot
(seeds 1300-1313), the smoke log, the logic-test output, the published v4.2 results and the archived
exploratory Geant4 package. No registered seed (1100-1249) is read; none exists at freeze."""
import os, io, json, re, hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import mm
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle,
                                HRFlowable, KeepTogether, Image as RLImage)
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase.pdfmetrics import registerFontFamily

_DIR = os.path.dirname(os.path.abspath(__file__))
DOI = '10.5281/zenodo.25652702'
V42_POST = '10.5281/zenodo.25637333'
V42_PRE = '10.5281/zenodo.25590694'
V41B_POST = '10.5281/zenodo.25548836'
V41B_PRE = '10.5281/zenodo.25436040'
DATE = '2026-12-27'
AUTHOR = 'Won Shik Paik'


def J(f):
    return json.load(open(os.path.join(_DIR, f)))


def md5(f):
    return hashlib.md5(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()


def sha256(f):
    return hashlib.sha256(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()


CLO = J('v43_prefreeze_closure.json')
PIL = J('v43_pilot_results.json')
P42 = J('v42_prereg_results.json')
SMOKE = open(os.path.join(_DIR, 'smoke_run.log')).read()
LT = re.search(r'(\d+)/(\d+) passed', open(os.path.join(_DIR, 'logic_tests_v43_output.txt')).read())
RMD5 = md5('run_v43_prereg.py')
PA = PIL['analysis']; PC = PA['cells']; PB = PA['bootstrap']
KG = PIL['config']['k_grid']
C42 = P42['analysis']['cells']
G4LOG = open(os.path.join(_DIR, 'geant4_pilot', 'conv.log')).read()
G4REP = open(os.path.join(_DIR, 'geant4_pilot', 'repeat.log')).read()
G4N = int(re.search(r'converted (\d+)', G4LOG).group(1))
G4N2 = int(re.search(r'converted (\d+)', G4REP).group(1))
G4VER = re.search(r'Geant4 version Name: (\S+)', G4LOG).group(1)
G4ZIP = md5('ALP17_Geant4_Pilot.zip')

# ── styles (as v4.1b) ──
for name, path in [('DejaVu', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'),
                   ('DejaVu-Bold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'),
                   ('DejaVu-Italic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf'),
                   ('DejaVu-BoldItalic', '/usr/share/fonts/truetype/dejavu/DejaVuSans-BoldOblique.ttf')]:
    pdfmetrics.registerFont(TTFont(name, path))
registerFontFamily('DejaVu', normal='DejaVu', bold='DejaVu-Bold', italic='DejaVu-Italic', boldItalic='DejaVu-BoldItalic')
FONT, FONTB, FONTI = 'DejaVu', 'DejaVu-Bold', 'DejaVu-Italic'
BLUE = HexColor('#2c5f8a'); GREY = HexColor('#888888'); LTGREY = HexColor('#dddddd')
WHITE = HexColor('#ffffff'); LTYELLOW = HexColor('#fff8e1'); LTGREEN = HexColor('#e8f5e9')
sTitle = ParagraphStyle('T', fontName=FONTB, fontSize=16, leading=20, textColor=BLUE, alignment=TA_CENTER, spaceAfter=4*mm)
sSub = ParagraphStyle('S', fontName=FONT, fontSize=10, leading=13, textColor=GREY, alignment=TA_CENTER, spaceAfter=6*mm)
sSubMain = ParagraphStyle('SM', parent=sSub, fontSize=11, textColor=BLUE)
sH1 = ParagraphStyle('H1', fontName=FONTB, fontSize=13, leading=16, textColor=BLUE, spaceBefore=5*mm, spaceAfter=2.5*mm, keepWithNext=1)
sH2 = ParagraphStyle('H2', fontName=FONTB, fontSize=11, leading=14, textColor=BLUE, spaceBefore=4*mm, spaceAfter=2*mm, keepWithNext=1)
sBody = ParagraphStyle('B', fontName=FONT, fontSize=9, leading=12, alignment=TA_JUSTIFY, spaceAfter=2*mm)
sBullet = ParagraphStyle('Bu', parent=sBody, leftIndent=6*mm, firstLineIndent=-3*mm, spaceAfter=1.5*mm)
sCap = ParagraphStyle('C', fontName=FONTI, fontSize=8, leading=10, textColor=GREY, spaceAfter=3*mm, alignment=TA_JUSTIFY)
sFoot = ParagraphStyle('F', fontName=FONTI, fontSize=7.5, leading=10, textColor=GREY, alignment=TA_CENTER, spaceBefore=3*mm)
sBox = ParagraphStyle('Bx', parent=sBody, backColor=LTYELLOW, borderPadding=4, spaceBefore=2*mm, spaceAfter=4*mm)
sGreen = ParagraphStyle('G', parent=sBody, backColor=LTGREEN, borderPadding=4, spaceBefore=2*mm, spaceAfter=4*mm)
sTH = ParagraphStyle('TH', fontName=FONTB, fontSize=8, leading=10, textColor=WHITE)
sTD = ParagraphStyle('TD', fontName=FONT, fontSize=8, leading=10, alignment=TA_CENTER)
sTDL = ParagraphStyle('TDL', fontName=FONT, fontSize=8, leading=10, alignment=TA_LEFT)
sTDB = ParagraphStyle('TDB', fontName=FONTB, fontSize=8, leading=10, alignment=TA_CENTER)
Rc, Rn = "R<sub>cat</sub>", "R<sub>null</sub>"
ULs, ULj = "UL<sub>single</sub>", "UL<sub>joint</sub>"
sz = "σ<sub>z</sub>"
C1c, C2c, C3c = '#257de0', '#f47230', '#00b894'


def P(t, s=sBody):
    return Paragraph(t, s)


def H(c):
    return [P(x, sTH) for x in c]


def table(h, rows, w):
    t = Table([h] + rows, colWidths=w, repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND', (0, 0), (-1, 0), BLUE), ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
                           ('GRID', (0, 0), (-1, -1), 0.4, LTGREY),
                           ('ROWBACKGROUNDS', (0, 1), (-1, -1), [WHITE, HexColor('#f7f9fc')]),
                           ('TOPPADDING', (0, 0), (-1, -1), 2), ('BOTTOMPADDING', (0, 0), (-1, -1), 2)]))
    return t


def ck(k, x):
    return f'{k:g},{x}'


def png(fig):
    bb = io.BytesIO(); fig.savefig(bb, format='png'); plt.close(fig); bb.seek(0)
    return bb


INK, INK2, GRID, NULLC, SHADE = '#191919', '#666666', '#e6e6e6', '#8c8c8c', '#f2f2f2'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'text.color': INK, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.edgecolor': '#bbbbbb', 'axes.linewidth': 0.6})


def _clean(a, ygrid=True):
    for sp in ('top', 'right'):
        a.spines[sp].set_visible(False)
    a.tick_params(labelsize=6.5, length=2.5, width=0.6)
    if ygrid:
        a.yaxis.grid(True, color=GRID, lw=0.6); a.set_axisbelow(True)




def ck(k, x):
    return f'{k:g},{x}'


Rm = "R<sub>cat</sub>"; Rf = "R<sub>cat</sub><super>floor</super>"; Rn = "R′<sub>null</sub>"
ULs, ULj = "UL<sub>single</sub>", "UL<sub>joint</sub>"
sz = "σ<sub>z</sub>"


def fig1():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), dpi=220, gridspec_kw=dict(width_ratios=[1.5, 1]))
    a = ax[0]; k = np.array(KG)
    for x, col, off in ((100, C1c, 1.0), (0, C2c, 1.05)):
        rm = [PC[ck(q, x)]['R_cat'] for q in KG]; rf = [PC[ck(q, x)]['R_cat_floor'] for q in KG]
        a.plot(k * off, rm, 'o-', color=col, lw=1.6, ms=4.2, mec='white', mew=0.8, label=f'model, x = {x}', zorder=4)
        a.plot(k * off, rf, 's:', color=col, lw=0.9, ms=3, alpha=0.6, label=f'floor (v4.2 rule), x = {x}', zorder=3)
        for q in KG:
            b = PB.get(ck(q, x))
            if b and b.get('R_lo95') is not None:
                a.vlines(q * off, b['R_lo95'], b['R_hi95'], color=col, lw=1.0, alpha=0.8, zorder=3)
    rn = [PC[ck(q, 100)]['R_null'] for q in KG]
    a.plot(k, rn, color=NULLC, lw=0.9, ls=(0, (4, 2)), label="R'_null (closure, x = 100)")
    a.axhline(1, color=INK2, lw=0.6)
    a.set_xscale('log'); a.minorticks_off(); a.set_xticks(KG); a.set_xticklabels([f'{q:g}' for q in KG])
    a.set_xlim(0.21, 1.8); a.set_ylim(0.68, 1.06)
    a.set_xlabel('resolution scale k (≈ σ_z in mm)', fontsize=6.8); a.set_ylabel('R = UL_joint / UL_single', fontsize=6.8)
    a.set_title('(a) pilot: category ratio with the model background', fontsize=7, loc='left', color=INK)
    a.legend(fontsize=5.4, frameon=False, loc='lower right', ncol=1)
    _clean(a)
    b = ax[1]
    c = PC[ck(1, 100)]
    tpl = {}
    import csv as _csv
    for r in _csv.DictReader(open(os.path.join(_DIR, 'v43_pilot_templates.csv'))):
        if r['k'] == '1' and r['x'] == '100' and r['quantity'] in ('n_cut', 'n_all'):
            tpl.setdefault((r['quantity'], r['category']), []).append([float(r[f'bin{i}']) for i in range(7)])
    edges = np.array([0, 10, 14, 17, 20, 24, 35, 60]); w = np.diff(edges); x0 = edges[:-1]
    xc = 0.5 * (edges[:-1] + edges[1:])
    for cat, col, off in (('near', C1c, -0.6), ('far', C2c, 0.6)):
        nc = np.sum(tpl[('n_cut', cat)], axis=0); na = np.sum(tpl[('n_all', cat)], axis=0)
        exp = nc.sum() * na / na.sum()
        b.step(np.r_[edges[:-1], edges[-1]], np.r_[exp / w, exp[-1] / w[-1]], where='post', color=col, lw=1.2,
               label=f'{cat}: uncut shape')
        b.errorbar(xc + off, nc / w, yerr=np.sqrt(nc) / w, fmt='o', color=col, ms=3.5, mec='white', mew=0.6,
                   elinewidth=0.8, capsize=0, label=f'{cat}: cut counts')
    b.set_xlim(0, 60); b.set_xlabel('dielectron mass (MeV)', fontsize=6.8); b.set_ylabel('counts per MeV (8 seeds)', fontsize=6.8)
    b.set_title('(b) pilot k = 1, x = 100: shape check', fontsize=7, loc='left', color=INK)
    b.legend(fontsize=5.4, frameon=False, loc='upper right', ncol=2)
    b.set_ylim(0, None)
    _clean(b)
    fig.tight_layout(w_pad=1.8)
    return png(fig)


OUT = os.path.join(_DIR, 'ALP-ttbar_Toy-MC_v4.3_Pre-Registration_Pre-Specified-Background-Model-for-Near-Far-Material-'
                   f'Categories-in-Joint-Dielectron-Mass-Fit-in-Simplified-LHCb-VELO-Geometry_{DATE}.pdf')
doc = SimpleDocTemplate(OUT, pagesize=A4, leftMargin=20*mm, rightMargin=20*mm, topMargin=18*mm, bottomMargin=18*mm,
                        title='ALP-ttbar Toy MC v4.3 Pre-Registration', author=AUTHOR)
S = []
S.append(P("ALP → e<super>+</super>e<super>−</super> Toy MC v4.3 — Pre-Registration", sTitle))
S.append(P("A Pre-Specified Background Model for Near/Far Material Categories in a Joint Dielectron Mass Fit in a "
           "Simplified LHCb VELO Geometry", sSubMain))
S.append(P(f"{AUTHOR} (Independent Researcher, Auckland, New Zealand)&nbsp;&nbsp;|&nbsp;&nbsp;DOI: {DOI}"
           f"&nbsp;&nbsp;|&nbsp;&nbsp;{DATE}<br/>Follows: v4.2 pre-registration, DOI {V42_PRE}; v4.2 post-registration, "
           f"DOI {V42_POST}", sSub))
S.append(HRFlowable(width="100%", thickness=0.5, color=GREY)); S.append(Spacer(1, 4*mm))

c42 = lambda k, x: C42[ck(k, x)]
g0 = CLO['g0']
S.append(P("1. Abstract", sH1))
S.append(P(
    f"v4.1b and v4.2 (DOI {V42_POST}) found that a joint near/far dielectron mass fit after the full material-tag cut "
    f"lowers the toy expected-limit indicator, but with nearly empty background templates the result depended on a "
    f"per-bin floor of 0.05. v4.3 replaces the floor by a background model fixed in advance: in each category the mass "
    f"shape is taken from the uncut base sample, which is filled in every bin, and the normalisation from the number of "
    f"candidates that survive the cut, with a Jeffreys estimate (n + ½)/(N + 1) so that it stays positive when no "
    f"candidate survives. An information-free reference {Rn}, in which the model background is split between the "
    f"categories in proportion to the signal, checks that the statistic returns 1 when the categories carry no "
    f"information. The scan uses k = {', '.join(f'{q:g}' for q in KG)} (v4.2 resolution scale) at overlay x = 0 and "
    f"100 on 100 new seeds (1100–1199; calibration 1200–1249). The primary prediction is that the fine-resolution "
    f"gain survives without a floor: the paired-bootstrap 95% upper bound of {Rm} lies below 1 at k = 0.25 and 0.5 "
    f"(x = 100). The record also contains a separate, unregistered Geant4 closure check of photon conversion in thin "
    f"silicon (§6)."))
S.append(P(
    f"<b>Pre-freeze status.</b> G0 reproduced {g0['n_values']} published v4.2 template values with {g0['n_mismatches']} "
    f"mismatches; logic tests {LT.group(1)}/{LT.group(2)} passed; smoke test {'PASS' if 'PASS' in SMOKE else 'FAIL'}; "
    f"an exploratory pilot (seeds 1300–1313) set the predictions. Seeds 1100–1249 have not been run.", sGreen))

S.append(P("Notation", sH2))
nt = [["k", f"resolution scale of v4.2: {sz} → k {sz}, z<sub>m</sub> → z + k (z<sub>m</sub> − z); k = 1 is the toy "
            f"(median {sz} = 1.00 mm)"],
      ["near, far", f"near if z<sub>m</sub> lies within the band half-width + 2{sz} of a band centre; far otherwise"],
      ["n<sub>cut</sub>, n<sub>all</sub>", "unweighted background counts after and before the full-tag cut, summed over seeds"],
      ["ε<sub>c</sub>", "Jeffreys cut efficiency (n<sub>cut,c</sub> + ½)/(n<sub>all,c</sub> + 1) of category c"],
      ["B<sub>c,b</sub>", "model background: ε<sub>c</sub> times the seed-averaged uncut template of category c, mass bin b"],
      [Rm, f"{ULj}/{ULs} with the model background (no floor); below 1 the categories help"],
      [Rf, f"the same ratio with the floor rule of v4.1b and v4.2 (reported for comparison)"],
      [Rn, "information-free reference: model background split between near and far in proportion to the signal"],
      ["x", "pile-up overlay strength of the toy (0 or 100)"]]
S.append(table(H(["Symbol", "Meaning"]), [[P(a_, sTDB), P(b_, sTDL)] for a_, b_ in nt], [26*mm, 144*mm]))

S.append(P("2. Background and Question", sH1))
S.append(P(
    f"<b>What v4.2 left open.</b> The floor rule gives every empty bin 0.05 expected events. Because the single fit sums "
    f"the floored near and far templates, an empty bin counts twice in the single fit and once per category in the joint "
    f"fit, so the joint fit gains even without information. v4.2 measured this with R<sub>null</sub>, the ratio for zero "
    f"background (every bin floored), and counted only the gain beyond it: at x = 100, D = "
    f"{100 * c42(0.25, 100)['D']:+.1f}, {100 * c42(0.5, 100)['D']:+.1f} and {100 * c42(1, 100)['D']:+.1f} percentage "
    f"points at k = 0.25, 0.5 and 1. That reference is exact when every bin is floored, but it overstates the artefact "
    f"in cells where real background survives and only a few bins are floored (k = 1, x = 100 had "
    f"{c42(1, 100)['n_bins_floored']} of 14). A floor-free background model removes the artefact itself, so the "
    f"reference becomes exactly 1."))
S.append(P(
    "<b>Why this model.</b> In the pilot (eight seeds summed, per cell) the uncut base sample holds 130,462–131,488 "
    "conversion candidates in the near category and 344–1,507 in the far category, while after the cut 0–226 (near) "
    "and 0–48 (far) are left. The uncut shape is therefore far better determined than the cut counts. Taking the shape before the cut and the normalisation after it is the usual control-sample approach; it "
    "assumes that the cut does not sculpt the mass shape within a category. That assumption is tested (G-test, S3) and "
    "a variant with the shape taken from the smoothed cut counts (M2) is reported.", sBody))
S.append(P(f"<b>Question.</b> Without a floor, does the near/far split still lower the expected limit at fine "
           f"resolution; how much remains at the toy resolution; and does the gain vanish at k = 1.5?", sBox))

S.append(P("3. Design", sH1))
S.append(P("3.1 Samples and selection (as v4.2)", sH2))
rows = [["Geometry, response", "simplified LHCb VELO of v4.0 (13 bands), configuration A1, F_MAT = 0.25; arm M; 17 MeV "
                               "ALP; conversion background with the 1% tail trimming; fit term L0"],
        ["Resolution scale", f"k ∈ {{{', '.join(f'{q:g}' for q in KG)}}}, applied as in v4.2 (k = 1 is the published toy); "
                             f"v4.2 found no information from k = 1.5, so larger k are not run"],
        ["Overlay", "x = 0 and x = 100"],
        ["Seeds", "evaluation 1100–1199 (100); calibration 1200–1249 (50); excluded 50–1049 and the pilot 1300–1313"],
        ["Full-tag cut", "for each (k, x): scan1 on every calibration seed; t = median_low of the 50 values"],
        ["Templates", "per seed: weighted signal and background yields after and before the cut, and unweighted "
                      "background counts after and before the cut, in near and far × 7 mass bins (0, 10, 14, 17, 20, 24, "
                      "35, 60 MeV)"]]
S.append(table(H(["Item", "Value"]), [[P(a_, sTDL), P(b_, sTDL)] for a_, b_ in rows], [34*mm, 136*mm]))
S.append(P("3.2 Background model and statistic", sH2))
for t in [
    "• <b>Model.</b> B<sub>c,b</sub> = ε<sub>c</sub> · B̄<sub>all,c,b</sub>, with ε<sub>c</sub> = (n<sub>cut,c</sub> + ½)/"
    "(n<sub>all,c</sub> + 1) from counts summed over the evaluation seeds and B̄<sub>all</sub> the seed-averaged uncut "
    "template. No floor is applied; G1 checks that every uncut bin is filled.",
    "• <b>Statistic.</b> Unchanged from v4.1b: Poisson bins, ordering Σ n ln(1 + μs/b), CLs-like ratio at the "
    "background-only median, 0.05 crossing by Brent's method, 16,000 toys, seed 7261; the single fit uses the summed "
    "model background.",
    f"• <b>Reference {Rn}.</b> The total model background in each mass bin is split between near and far in proportion "
    "to the signal, so that s/b is the same in both categories. The joint fit then carries no extra information and "
    "should return 1 up to toy noise (gate G2, |R′<sub>null</sub> − 1| &lt; 0.05 in every cell; the pilot showed toy "
    "noise up to 0.03). The registered gain measure is therefore R<sub>cat</sub> against 1.",
    "• <b>Comparison.</b> The floor-based ratio of v4.2 (floor 0.05) is computed on the same templates.",
    "• <b>Shape check.</b> In each category with at least 20 pooled cut counts, a G-test (6 degrees of freedom) of the "
    "cut counts against the uncut shape.",
    "• <b>Variant M2</b> (reported, no prediction): the same ε<sub>c</sub>, but the shape taken from the pooled cut "
    "counts smoothed towards the uncut shape with 7 pseudo-counts.",
]:
    S.append(P(t, sBullet))
S.append(P("3.3 Paired bootstrap and failure handling", sH2))
S.append(P(
    "For (k, x) = (0.25, 100), (0.5, 100), (1, 100) and (1, 0): 200 replicates of 100 seed indices drawn with replacement "
    "(numpy default_rng, seed 43201), the same index sets for every cell; in each replicate ε<sub>c</sub>, the shape and "
    "R<sub>cat</sub> are recomputed from the drawn seeds. The 2.5 and 97.5 percentiles are read as a stability check, not "
    "a calibrated confidence interval. If G0 fails the runner stops before any registered seed is generated; a UL "
    "without a 0.05 crossing is recorded as missing and never replaced; a bootstrap interval needs at most 10 of 200 "
    "failures; a core prediction that cannot be evaluated makes the verdict INDETERMINATE."))

S.append(P("4. Gates and Pre-Freeze Runs", sH1))
rows = [["G0", "v4.2 reproduction", f"at k = 0.25 and 1, x = 0 and 100, the v4.2 per-seed templates of seeds 900–902 "
                                    f"(published thresholds) are reproduced exactly ({g0['n_values']} values)"],
        ["G1", "Structure", "seeds disjoint; thresholds defined; worker state and L0 identity; subsets; finite; every uncut "
                            "bin filled; 100 seeds × 8 cells complete"],
        ["G2", "Statistic closure", f"|{Rn} − 1| &lt; 0.05 in every cell"]]
S.append(table(H(["Gate", "Name", "Criterion"]), [[P(a_, sTDB), P(b_, sTDL), P(c_, sTDL)] for a_, b_, c_ in rows],
               [14*mm, 30*mm, 126*mm]))
for t in [
    f"• <b>G0:</b> {'PASS' if g0['passed'] else 'FAIL'}; {g0['n_values']} values, {g0['n_mismatches']} mismatches.",
    f"• <b>Smoke test</b> on unregistered seeds 0–3 (calibration 4–5): {'PASS' if 'PASS' in SMOKE else 'FAIL'}.",
    f"• <b>Logic tests:</b> {LT.group(1)}/{LT.group(2)} passed (inputs, seeds, model and M2 algebra, null construction, "
    f"G-test, gates, decision boundaries).",
    f"• <b>Environment at freeze:</b> Python {CLO['environment']['python']}, NumPy {CLO['environment']['numpy']}, "
    f"SciPy {CLO['environment']['scipy']}.",
]:
    S.append(P(t, sBullet))
S.append(P("4.1 Exploratory pilot (not registered)", sH2))
S.append(P(
    "Seeds 1300–1307 (calibration 1310–1313), 50 bootstrap draws. A first pilot run on the same seeds used "
    "D′ = R′<sub>null</sub> − R<sub>cat</sub> as the gain measure and a G2 tolerance of 0.02; it showed that "
    "R′<sub>null</sub> scatters around 1 by up to 0.03 from toy noise, which would add that noise to every D′. The design "
    "was changed before any registered seed was run: the gain is now R<sub>cat</sub> against the exact reference 1, G2 "
    "uses 0.05, and M2 was added. That first run is archived as v43_pilot0_results_superseded.json; the table below is "
    "from the final code. After the pilot, and before publication, one further change was made: the absolute deviations "
    "in C3, S2 and G2 are now rounded to 10 decimals before the comparison, like all other values, so that a deviation of "
    "exactly 0.03 or 0.05 is not confirmed by a floating-point remainder (0.82 − 0.79 = 0.029999…). Boundary tests for "
    "every criterion were added. Re-evaluating the pilot results with the final runner gives the same status for every "
    "prediction and gate. The pilot was produced with runner md5 c8d30125b2fd64a02d2977391ed3fd4a."))
rows = []
for q in KG:
    for x in (0, 100):
        c = PC[ck(q, x)]
        rows.append([f'{q:g}', str(x), f"{c['threshold']:g}", f"{c['n_cut'][0]} / {c['n_cut'][1]}",
                     f"{c['R_cat']:.3f}", f"{c['R_cat_floor']:.3f}", f"{c['R_null']:.3f}",
                     "–" if c['R_cat_M2'] is None else f"{c['R_cat_M2']:.3f}",
                     " / ".join("–" if p is None else ("&lt;0.01" if p < 0.01 else f"{p:.2f}") for p in c['shape_gof_p'])])
S.append(table(H(["k", "x", "t", "n<sub>cut</sub> near / far", Rm, Rf, Rn, "M2", "G-test p near / far"]),
               [[P(t_, sTD) for t_ in r_] for r_ in rows],
               [12*mm, 10*mm, 10*mm, 26*mm, 18*mm, 18*mm, 18*mm, 16*mm, 42*mm]))
S.append(P("Table 1. Pilot cells (8 seeds). n<sub>cut</sub> pooled over seeds; '–' marks a G-test with fewer than 20 "
           "counts.", sCap))
S.append(RLImage(fig1(), width=165*mm, height=165*mm * 2.6 / 7.2))
S.append(P("Figure 1. Pilot. (a) R<sub>cat</sub> with the model background (solid, 50-draw bootstrap ranges) and with "
           "the floor rule of v4.2 (dotted), and R′<sub>null</sub> (dashed). (b) Pooled cut counts at k = 1, x = 100 "
           "against the uncut shape normalised to the same total, per category.", sCap))

S.append(P("5. Predictions", sH1))
S.append(table(H(["ID", "Tier", "Criterion"]),
               [[P(p['id'], sTDB), P(p['tier'], sTDL), P(p['criterion'].replace('<', '&lt;').replace('>', '&gt;'), sTDL)]
                for p in PIL['predictions']], [12*mm, 28*mm, 130*mm]))
S.append(P("5.1 Expectations from the pilot", sH2))
pv = {p['id']: p for p in PIL['predictions']}
for t in [
    f"<b>C1.</b> In the pilot the upper bounds are {PB['0.25,100']['R_hi95']:.3f} (k = 0.25) and "
    f"{PB['0.5,100']['R_hi95']:.3f} (k = 0.5). At fine resolution nearly all surviving background is in the narrow near "
    f"window and the far category is almost background-free, so the gain should not depend on the floor.",
    f"<b>C2, C3.</b> The pilot ratios at x = 100 are {PC['0.25,100']['R_cat']:.3f}, {PC['1,100']['R_cat']:.3f} and "
    f"{PC['1.5,100']['R_cat']:.3f} at k = 0.25, 1 and 1.5. At k = 1.5 almost nothing survives the cut and both fits are "
    f"limited by the signal alone, so the ratio should be close to 1.",
    f"<b>C4.</b> The pilot gives {PC['1,100']['R_cat']:.3f} with upper bound {PB['1,100']['R_hi95']:.3f}, against "
    f"D = {100 * c42(1, 100)['D']:+.1f} pp in v4.2. If confirmed, the marginal v4.2 result at k = 1 was caused by the "
    f"conservative all-floor reference rather than by a lack of information.",
    f"<b>S1.</b> Without overlay the pilot upper bound at k = 1 is {PB['1,0']['R_hi95']:.3f}, close to 1; v4.2 also found "
    f"no resolved gain there.",
    f"<b>S2, S3.</b> With {PC['1,100']['n_cut'][0]} + {PC['1,100']['n_cut'][1]} pooled cut counts at k = 1, x = 100 "
    f"the model and the floor rule nearly agree ({PC['1,100']['R_cat']:.3f} against {PC['1,100']['R_cat_floor']:.3f}). "
    f"The pilot G-tests at k = 1 give p ≥ 0.05; at finer k the near shape is sculpted (Table 1), which M2 tracks.",
    "<b>D1.</b> As in v4.1b and v4.2, the categories add to the cut and do not replace it.",
]:
    S.append(P(t, sBody))
S.append(P("5.2 Decision rules", sH2))
for t in [
    "• Values, and the absolute deviations computed from them (C3, S2, G2), are rounded to 10 decimals before comparison; "
    "criteria are as written (strict for '&lt;' and '&gt;', inclusive for '≥'), so a value exactly on a strict boundary "
    "is refuted.",
    "• NOT EVALUATED if any gate fails; INDETERMINATE if any of C1–C4 is NOT EVALUABLE; NOT SUPPORTED if C1 is refuted; "
    "SUPPORTED if C1–C4 are all confirmed; PARTIAL otherwise.",
    "• Reported for every cell: thresholds, counts, ε<sub>c</sub>, model and floor ratios, R′<sub>null</sub>, M2, G-tests, "
    "the released diagnostic and per-seed templates. Bootstrap draws are made and reported only for the four "
    "bootstrap cells (0.25, 100), (0.5, 100), (1, 100) and (1, 0).",
]:
    S.append(P(t, sBullet))

S.append(P("6. Exploratory Geant4 Closure Check (not registered)", sH1))
S.append(P("This section is separate from the registered study: it plays no part in any gate, prediction or verdict. "
           "It records a first check of a Geant4 tool chain, the start of the parallel Geant4 track of §9.2.", sBox))
rows = [["Purpose", "check that a small Geant4 job reproduces the textbook photon-conversion probability in thin silicon"],
        ["Run by", "an independent computing environment outside this series' own (Geant4 could not be installed here); "
                   "code, logs and checksums archived unchanged in geant4_pilot/"],
        ["Software", f"{G4VER} (Python bindings geant4-pybind 0.1.4), physics list FTFP_BERT, serial run manager"],
        ["Set-up", "one silicon slab, 200 μm (G4_Si) in vacuum; 5 GeV photons at normal incidence; 100,000 events; seed "
                   "172513; counts conversions ('conv' process) of the primary photon inside the silicon"],
        ["Result", f"{G4N} conversions = {100 * G4N / 1e5:.3f}% ± {100 * np.sqrt(G4N) / 1e5:.3f}% (statistical); "
                   f"repeated with the same seed: {G4N2} (identical logs)"],
        ["Expectation", "high-energy limit (7/9)·t/X<sub>0</sub> = (7/9)·0.200/93.7 = 0.166%; at 5 GeV the pair cross "
                        "section is a few per cent below this limit, well within the statistical uncertainty"],
        ["Caveats", "Geant4 reported that one or more data sets were not found; datasets.txt lists the data sets that were "
                    "installed. Whether the missing ones affect this result was not independently verified. No "
                    "detector response, magnetic field or reconstruction"],
        ["Archive", f"ALP17_Geant4_Pilot.zip md5 {G4ZIP}; SHA256SUMS verified for all 8 files"]]
S.append(table(H(["Item", "Value"]), [[P(a_, sTDL), P(b_, sTDL)] for a_, b_ in rows], [26*mm, 144*mm]))
S.append(P(
    "The same package contains a separate kinematic calculation (test17.py): the transverse separation of the e<super>+"
    "</super> and e<super>−</super> of a 17 MeV ALP decaying isotropically in its rest frame, 10 mm downstream, with "
    "median 391.6, 78.3 and 39.2 μm for ALP energies of 1, 5 and 10 GeV. It uses Geant4 only to measure a distance to a "
    "plane, agrees with the straight-line formula to 10<super>−15</super> mm, and includes no material, field or sensor "
    "response; it is a kinematic illustration, not a Geant4 simulation result.", sBody))

S.append(P("7. Interpretive Limits", sH1))
for t in [
    "• The model assumes that the cut does not change the mass shape within a category; the G-test and M2 bound this "
    "assumption but do not remove it.",
    "• The Jeffreys estimate fixes the normalisation of categories with no surviving candidate to about half an event "
    "out of the uncut count; with tiny backgrounds both fits are limited by the signal and the ratio tends to 1.",
    f"• The resolution scan multiplies the toy's {sz}; for this signal a field-free free-vertex estimate in the VELO is "
    "tens of millimetres (v4.2), so the results describe the toy method, not LHCb.",
    "• The geometry is the one-dimensional line-of-flight caricature of v4.0; the only background is material "
    "conversions; the UL is the pilot's indicator, not an analysis limit.",
]:
    S.append(P(t, sBullet))

S.append(P("8. Archived Code and Outputs", sH1))
S.append(P(
    f"run_v43_prereg.py (md5 {RMD5}; --closure, --pilot, --smoke, full run), logic_tests_v43.py and output, "
    "v43_prefreeze_closure.json, v43_pilot_results.json, v43_pilot_templates.csv, v43_pilot_prediction_scorecard.csv, "
    "pilot_run.log, the superseded first pilot (v43_pilot0_results_superseded.json, pilot0_run_superseded.log), "
    "closure_run.log, smoke_run.log, generate_v43_prereg.py; geant4_pilot/ and ALP17_Geant4_Pilot.zip (unchanged); "
    "unchanged and MD5-verified: run_v42_prereg.py with its registered outputs (v42_prereg_results.json, "
    "v42_prereg_templates.csv, v42_prereg_prediction_scorecard.csv), run_v41b_prereg.py … run_v32_prereg.py, fit-term and "
    "geometry modules, reference data and frozen/. The registered run writes v43_registered_closure.json, "
    "v43_prereg_results.json, v43_prereg_templates.csv and v43_prereg_prediction_scorecard.csv.",
    ParagraphStyle('BL', parent=sBody, alignment=TA_LEFT)))

S.append(P("9. Future Directions", sH1))
S.append(P("Plan only: criteria and margins of later studies are fixed in their own pre-registrations. Order: v4.3 → "
           "hit-pattern categories → realistic response checks → later candidates, with a parallel Geant4 track (9.2).",
           sBox))
S.append(P("9.1 Next studies", sH2))
for t in [
    "• <b>Hit-pattern categories.</b> A field-free response in which each electron is assigned the first module with a "
    "hit, so that categories depend on module granularity rather than on a free-vertex σ<sub>z</sub>. The background "
    "model of v4.3 carries over; the first question is whether such categories separate conversions from ALP decays at "
    "all, before any limit is computed.",
    "• <b>FCC-ee.</b> Whether near/far categories help there remains open; it needs a dedicated toy with the solenoid "
    "field, geometry and production of FCC-ee.",
    "• <b>Later.</b> A resolution-aware longitudinal term; π<super>0</super> Dalitz pairs; a two-dimensional geometry. "
    "Full-chain simulation with the experiments' own software is outside the scope of this series.",
]:
    S.append(P(t, sBullet))
S.append(P("9.2 Parallel Geant4 track", sH2))
S.append(P(
    "From v4.3 on, each toy ingredient that a study relies on is to be cross-checked by a small, independent Geant4 job "
    "run alongside the toy. The §6 check is the first step: it shows that the tool chain installs, runs reproducibly and "
    "returns a textbook value; it is a closure test of the tool chain, not a detector validation. The track is "
    "validation, not part of any registered verdict, unless a later pre-registration says otherwise.", sBody))
for t in [
    "• <b>Procedure.</b> (i) The toy reference value is computed and recorded before the Geant4 job is run; (ii) the job "
    "specification (geometry, material, particle, energies, incidence angles, number of events, seeds, Geant4 version, "
    "physics list) is fixed in writing; (iii) the job may run in a separate computing environment where Geant4 and its "
    "data sets can be installed; (iv) code, logs, environment and SHA256 checksums are archived unchanged with the next "
    "record; (v) a disagreement changes a toy parameter only through a later pre-registered version.",
    "• <b>G4-1 Conversion probability.</b> Silicon thickness 100–900 μm, photon energies 0.5–20 GeV, normal incidence "
    "and the toy's line-of-flight angle (η = 2, about 15.4° to the beam axis), against (7/9)·t/X<sub>0</sub> and the "
    "conversion probability per material band assumed by the toy.",
    "• <b>G4-2 Conversion position.</b> The distribution of conversion points inside a module (sensor, ASIC, substrate "
    "stack), against the toy's uniform band of half-width 0.65 mm.",
    "• <b>G4-3 Multiple scattering and energy loss.</b> e<super>+</super> and e<super>−</super> of 0.5–10 GeV through one "
    "and several silicon layers (building on the §6 geometry), against the toy's multiple-scattering term and the "
    "Highland formula; energy loss and bremsstrahlung tails of the pair.",
    "• <b>G4-4 Conversion pairs.</b> Opening angle and invariant mass of conversion pairs after the first layers. In the "
    "toy a conversion has zero opening angle and its mass comes only from the smearing, so this check bears directly on "
    "the background mass shape used by the v4.3 model.",
    "• <b>G4-5 Hit pattern.</b> A VELO-like stack of thin layers with the module spacing of v4.0, recording which layers "
    "the e<super>+</super>e<super>−</super> of an ALP decay and of a conversion first hit: the input for the hit-pattern "
    "categories of 9.1. The kinematic separation of test17.py (39–392 μm at 10 mm for 1–10 GeV) is the straight-line "
    "baseline that G4-3 and G4-5 extend with material.",
    "• <b>Scope.</b> Small samples within the computing available; no reconstruction, alignment or trigger; photon or "
    "electron energy and incidence angle are stated with every result.",
]:
    S.append(P(t, sBullet))

S.append(P("10. DOI Chain", sH1))
chain = [("<b>v4.3 prereg</b>", DOI, "Pre-specified background model for the near/far categories (this document)"),
         ("v4.2 post-reg", V42_POST, "Vertex-resolution scan — results (PARTIAL)"),
         ("v4.2 prereg", V42_PRE, "Vertex-resolution scan of the near/far categories"),
         ("v4.1b post-reg", V41B_POST, "Near/far material categories — results (SUPPORTED, floor caveat)"),
         ("v4.1b prereg", V41B_PRE, "Near/far material categories in a joint mass fit")]
S.append(table(H(["Version", "DOI", "Description"]), [[P(a_, sTDB if a_.startswith('<b>') else sTD), P(b_, sTD), P(c_, sTDL)]
                                                       for a_, b_, c_ in chain], [28*mm, 50*mm, 92*mm]))
REFS = ["[E1] J. Alimena et al., arXiv:2610.38932 [hep-ph] (2026).",
        "[I4] P. Ilten, J. Thaler, M. Williams, W. Xue, Dark photons from charm mesons at LHCb, Phys. Rev. D 92 (2015) "
        "115017, arXiv:1509.06765.",
        "[G4] S. Agostinelli et al. (Geant4), Nucl. Instrum. Meth. A 506 (2003) 250; J. Allison et al., IEEE Trans. Nucl. "
        "Sci. 53 (2006) 270; Nucl. Instrum. Meth. A 835 (2016) 186.",
        "[PDG] Particle Data Group, Review of Particle Physics, Passage of particles through matter (pair production, "
        "7/9 X<sub>0</sub>).",
        "[J1] H. Jeffreys, Theory of Probability, 3rd ed., Oxford (1961).",
        "[N1] B. A. Nosek, C. R. Ebersole, A. C. DeHaven, D. T. Mellor, The preregistration revolution, Proc. Natl. "
        "Acad. Sci. USA 115 (2018) 2600.",
        f"[I1] {AUTHOR}, v4.2 pre-registration, DOI: {V42_PRE}. [I2] {AUTHOR}, v4.2 post-registration, DOI: {V42_POST}."]
S.append(KeepTogether([P("11. References", sH1), P(REFS[0])]))
for r_ in REFS[1:-1]:
    S.append(P(r_))
S.append(KeepTogether([P(REFS[-1]), Spacer(1, 3*mm), HRFlowable(width="100%", thickness=0.5, color=GREY),
                       P(f"Frozen simulation modules unchanged since v3.0 (MD5-verified). Pre-registration DOI {DOI}.", sFoot)]))
doc.build(S)
print(OUT)
