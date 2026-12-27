#!/usr/bin/env python3
"""Logic tests for the v4.3 runner (no registered seed is generated)."""
import os, sys, json, hashlib
import numpy as np

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
import run_v43_prereg as R

N = 0
FAILED = []


def check(name, cond):
    global N
    N += 1
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")
    if not cond:
        FAILED.append(name)


def md5(f):
    return hashlib.md5(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()


# ── published inputs ──
check('v4.2 runner MD5', md5('run_v42_prereg.py') == R.R42_MD5)
check('v4.2 templates MD5', md5('v42_prereg_templates.csv') == R.TPL42_MD5)
check('v4.2 results MD5', md5('v42_prereg_results.json') == R.RES42_MD5)
check('G0 seeds are v4.2 evaluation seeds', set(R.G0_SEEDS) <= set(range(900, 1000)))

# ── grid and seeds ──
check('k grid', R.K_GRID == (0.25, 0.5, 1.0, 1.5))
check('overlay values', R.XS == (0, 100))
check('evaluation seeds 1100-1199', R.EVAL_SEEDS == list(range(1100, 1200)))
check('calibration seeds 1200-1249', R.CAL_SEEDS == list(range(1200, 1250)))
check('evaluation and calibration disjoint', not set(R.EVAL_SEEDS) & set(R.CAL_SEEDS))
check('registered seeds disjoint from earlier and pilot seeds',
      not (set(R.EVAL_SEEDS) | set(R.CAL_SEEDS)) & R.EARLIER)
check('v4.2 seeds counted as earlier', set(range(860, 1050)) <= R.EARLIER)
check('bootstrap 200, seed 43201', R.N_BOOT == 200 and R.BOOT_SEED == 43201)
check('bootstrap seed differs from v4.1b and v4.2', R.BOOT_SEED not in (41201, 42201))
check('toy statistic unchanged', R.B.N_TOYS == 16000 and R.B.TOY_SEED == 7261)

# ── background model ──
b_all = np.array([[10.0, 20, 30, 40, 50, 60, 70], [1.0, 2, 3, 4, 5, 6, 7]])
n_all = np.array([[100, 200, 300, 400, 500, 600, 700], [10, 20, 30, 40, 50, 60, 70]])
n_cut = np.array([[1, 2, 3, 4, 5, 6, 7], [0, 0, 0, 0, 0, 0, 0]])
bm, eps = R.model_background(b_all, n_cut, n_all)
check('Jeffreys efficiency near', np.isclose(eps[0], (28 + 0.5) / (2800 + 1)))
check('Jeffreys efficiency far with zero counts is positive', eps[1] > 0 and np.isclose(eps[1], 0.5 / 281))
check('model keeps the uncut shape', np.allclose(bm[0] / bm[0].sum(), b_all[0] / b_all[0].sum()))
check('model background positive everywhere', np.all(bm > 0))
check('no floor in the model', not np.any(np.isclose(bm, R.FLOOR)))
m2 = R.model_background_m2(b_all, n_cut, n_all)
check('M2 keeps the same category totals', np.allclose(m2.sum(axis=1), bm.sum(axis=1)))
check('M2 with zero cut counts equals the uncut shape', np.allclose(m2[1], bm[1]))
check('M2 positive everywhere', np.all(m2 > 0))
s = np.array([[1.0, 2, 3, 4, 5, 6, 7], [7.0, 6, 5, 4, 3, 2, 1]])
bn = R.null_background(bm, s)
check('null keeps the total per bin', np.allclose(bn.sum(axis=0), bm.sum(axis=0)))
check('null makes s/b equal in both categories', np.allclose(s[0] / bn[0], s[1] / bn[1]))
check('null undefined for a zero signal bin', R.null_background(bm, np.array([[0.0] * 7, [1.0] * 7])) is None)
check('ul_model refuses non-positive background', R.ul_model(s, np.zeros((2, 7)))['joint'] is None)

# ── shape test ──
p = R.shape_gof(np.array([[10, 20, 30, 40, 50, 60, 70], [1, 0, 0, 0, 0, 0, 0]]), n_all)
check('G-test: identical shape gives p = 1', np.isclose(p[0], 1.0))
check('G-test: fewer than 20 counts gives None', p[1] is None)
p2 = R.shape_gof(np.array([[200, 0, 0, 0, 0, 0, 0], [0] * 7]), n_all)
check('G-test: strongly sculpted shape gives small p', p2[0] < 1e-6)

# ── gates and predictions ──
check('G2 tolerance 0.05', R.G2_TOL == 0.05)
g2 = R.g2_check(dict(cells={'a': dict(R_null=1.04), 'b': dict(R_null=0.97)}))
check('G2 passes within tolerance', g2['passed'])
check('G2 fails outside tolerance', not R.g2_check(dict(cells={'a': dict(R_null=1.06)}))['passed'])
check('G2 fails on a missing value', not R.g2_check(dict(cells={'a': dict(R_null=None)}))['passed'])
ids = [q[0] for q in R.PREDICTIONS]
check('eight predictions', ids == ['C1', 'C2', 'C3', 'C4', 'S1', 'S2', 'S3', 'D1'])
check('bootstrap cells cover the bootstrap criteria', set(R.BOOT_CELLS) == {(0.25, 100), (0.5, 100), (1.0, 100), (1.0, 0)})


def mk(status):
    return [dict(id=i, status=status.get(i, 'CONFIRMED')) for i in ids]


G = dict(g0=dict(passed=True), g1=dict(passed=True), g2=dict(passed=True))
check('all core confirmed -> SUPPORTED', R.verdict(G, mk({})) == 'SUPPORTED')
check('C1 refuted -> NOT SUPPORTED', R.verdict(G, mk({'C1': 'REFUTED'})) == 'NOT SUPPORTED')
check('C4 refuted -> PARTIAL', R.verdict(G, mk({'C4': 'REFUTED'})) == 'PARTIAL')
check('secondary refuted only -> SUPPORTED', R.verdict(G, mk({'S1': 'REFUTED', 'S3': 'REFUTED'})) == 'SUPPORTED')
check('core NOT EVALUABLE -> INDETERMINATE', R.verdict(G, mk({'C2': 'NOT EVALUABLE'})) == 'INDETERMINATE')
check('G2 failure -> NOT EVALUATED', R.verdict(dict(G, g2=dict(passed=False)), mk({})).startswith('NOT EVALUATED'))

cells = {}
for k in R.K_GRID:
    for x in R.XS:
        r = {0.25: 0.75, 0.5: 0.82, 1.0: 0.88, 1.5: 0.99}[k] + (0.05 if x == 0 else 0)
        cells[R.cell(k, x)] = dict(R_cat=r, R_cat_floor=r + 0.01, shape_gof_p=[0.3, 0.5], R_released=2.0)
bt = {R.cell(0.25, 100): dict(R_hi95=0.80), R.cell(0.5, 100): dict(R_hi95=0.90),
      R.cell(1.0, 100): dict(R_hi95=0.95), R.cell(1.0, 0): dict(R_hi95=1.02)}
res = dict(cells=cells, bootstrap=bt)
st = {q['id']: q['status'] for q in R.evaluate(res, True)}
check('synthetic: every prediction confirmed', all(v == 'CONFIRMED' for v in st.values()))
bt[R.cell(0.5, 100)]['R_hi95'] = 1.0
check('synthetic: upper bound = 1 refutes C1 (strict)', {q['id']: q['status'] for q in R.evaluate(res, True)}['C1'] == 'REFUTED')
bt[R.cell(0.5, 100)]['R_hi95'] = 0.90
cells[R.cell(1.0, 100)]['shape_gof_p'] = [None, 0.5]
check('synthetic: missing G-test makes S3 NOT EVALUABLE', {q['id']: q['status'] for q in R.evaluate(res, True)}['S3'] == 'NOT EVALUABLE')
check('no gates -> NOT EVALUATED', all(q['status'] == 'NOT EVALUATED' for q in R.evaluate(None, False)))

# ---- boundary tests for every decision threshold (exact boundary must fail strict criteria) ----
import copy
cells[R.cell(1.0, 100)]['shape_gof_p'] = [0.3, 0.5]
BASE = copy.deepcopy(res)
def status_of(pid, mutate):
    r = copy.deepcopy(BASE); mutate(r)
    return {q['id']: q['status'] for q in R.evaluate(r, True)}[pid]
def setc(k, x, key, val):
    return lambda r: r['cells'][R.cell(k, x)].__setitem__(key, val)
def setb(k, x, val):
    return lambda r: r['bootstrap'][R.cell(k, x)].__setitem__('R_hi95', val)
check('baseline restored: all confirmed', all(q['status'] == 'CONFIRMED' for q in R.evaluate(copy.deepcopy(BASE), True)))
def s2(a, b):
    def f(r):
        r['cells'][R.cell(1.0, 100)]['R_cat'] = a; r['cells'][R.cell(1.0, 100)]['R_cat_floor'] = b
    return f
check('S2 boundary: 0.82 vs 0.79 (|diff| = 0.03) -> REFUTED', status_of('S2', s2(0.82, 0.79)) == 'REFUTED')
check('S2 boundary: 0.79 vs 0.82 -> REFUTED', status_of('S2', s2(0.79, 0.82)) == 'REFUTED')
check('S2 just inside: 0.82 vs 0.7901 -> CONFIRMED', status_of('S2', s2(0.82, 0.7901)) == 'CONFIRMED')
check('C3 boundary: R_cat(1.5,0) = 0.95 -> REFUTED', status_of('C3', setc(1.5, 0, 'R_cat', 0.95)) == 'REFUTED')
check('C3 boundary: R_cat(1.5,100) = 1.05 -> REFUTED', status_of('C3', setc(1.5, 100, 'R_cat', 1.05)) == 'REFUTED')
check('C3 just inside: R_cat(1.5,100) = 1.0499 -> CONFIRMED', status_of('C3', setc(1.5, 100, 'R_cat', 1.0499)) == 'CONFIRMED')
check('C1 boundary: R_hi95(0.25,100) = 1 -> REFUTED', status_of('C1', setb(0.25, 100, 1.0)) == 'REFUTED')
check('C2 tie: R(0.25,100) = R(1,100) -> REFUTED', status_of('C2', setc(0.25, 100, 'R_cat', 0.88)) == 'REFUTED')
check('C2 tie: R(1,100) = R(1.5,100) -> REFUTED', status_of('C2', setc(1.0, 100, 'R_cat', 0.99)) == 'REFUTED')
check('C4 boundary: R_hi95(1,100) = 1 -> REFUTED', status_of('C4', setb(1.0, 100, 1.0)) == 'REFUTED')
check('S1 boundary: R_hi95(1,0) = 1 -> CONFIRMED (>=)', status_of('S1', setb(1.0, 0, 1.0)) == 'CONFIRMED')
check('S1 just below: R_hi95(1,0) = 0.9999 -> REFUTED', status_of('S1', setb(1.0, 0, 0.9999)) == 'REFUTED')
check('S3 boundary: p = 0.01 -> CONFIRMED (>=)', status_of('S3', setc(1.0, 0, 'shape_gof_p', [0.01, 0.5])) == 'CONFIRMED')
check('S3 just below: p = 0.0099 -> REFUTED', status_of('S3', setc(1.0, 0, 'shape_gof_p', [0.0099, 0.5])) == 'REFUTED')
check('D1 boundary: R_released = 1 -> REFUTED', status_of('D1', setc(0.5, 0, 'R_released', 1.0)) == 'REFUTED')
def g2(vals):
    return R.g2_check(dict(cells={c: dict(R_null=v) for c, v in zip(sorted(BASE['cells']), vals)}))['passed']
n_c = len(BASE['cells'])
check('G2 boundary: R_null = 1.05 -> fail', not g2([1.05] + [1.0] * (n_c - 1)))
check('G2 boundary: R_null = 0.95 -> fail', not g2([0.95] + [1.0] * (n_c - 1)))
check('G2 just inside: R_null = 1.0499 -> pass', g2([1.0499] + [1.0] * (n_c - 1)))
check('G2 missing value -> fail', not g2([None] + [1.0] * (n_c - 1)))

print(f"\n{N - len(FAILED)}/{N} passed")
sys.exit(1 if FAILED else 0)
