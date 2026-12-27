#!/usr/bin/env python3
"""ALP-ttbar Toy MC v4.3 pre-registered runner.

A pre-specified background model replacing the per-bin floor of v4.1b/v4.2 for the near/far
material categories (DOI 10.5281/zenodo.25652702), at resolution scales k = 0.25, 0.5, 1, 1.5
(v4.2 scale), overlay x = 0 and 100, fit term L0.

Background model (fixed here, before any registered seed is run). For each cell (k, x) and each
category c (near, far), with counts and yields summed or averaged over the evaluation seeds:

    eps_c = (n_cut_c + 1/2) / (n_all_c + 1)            (Jeffreys estimate of the cut efficiency)
    B_c,b = eps_c * Bbar_all_c,b                       (shape from the uncut base sample)

n_cut_c and n_all_c are unweighted candidate counts after and before the full-tag cut; Bbar_all is
the seed-averaged weighted base template. No floor is applied: every B_c,b is positive because the
base templates are filled in every bin.

Information-free reference R_null' (replaces the floor-based R_null of v4.2): the same total
model background in each mass bin, redistributed between near and far in proportion to the
signal in that bin, so that s/b is the same in both categories and the categories carry no
information. R_null' is expected to equal 1 up to toy noise (gate G2).

The registered gain measure is R_cat (model) itself, against the exact reference 1; the paired
bootstrap recomputes the model (eps, shape) and R_cat in each replicate. R_null' is a closure check
of the statistic (gate G2, tolerance 0.05 = toy-noise scale seen in the pilot). A sensitivity
variant M2 (shape from smoothed cut counts) is reported without prediction.

Modes
  --closure   G0: v4.2 per-seed templates (seeds 900-902, k = 0.25 and 1, published thresholds)
              reproduced exactly; writes v43_prefreeze_closure.json
  --pilot     exploratory pilot on seeds 1300-1307 (calibration 1310-1313)
  --smoke     pass/fail only, on unregistered seeds 0-3 (calibration 4-5), two bootstrap draws
  (none)      registered run: G0, then calibration 1200-1249 and evaluation 1100-1199.
"""
import os, sys, json, csv, time, hashlib, argparse, statistics, platform
import numpy as np
import scipy
from scipy.stats import chi2
import multiprocessing as mp

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)


def _md5(f):
    return hashlib.md5(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()


R42_MD5 = '3ed6008542efd2cb03a7e395e9a1fdc3'
TPL42_MD5 = '22a579485ea7ecec63a02cd21fe6c33e'
RES42_MD5 = 'fb63ddb61603a1adf61ab3f36324edcc'
if _md5('run_v42_prereg.py') != R42_MD5:
    sys.exit('run_v42_prereg.py does not match the published v4.2 runner (MD5).')
if _md5('v42_prereg_templates.csv') != TPL42_MD5 or _md5('v42_prereg_results.json') != RES42_MD5:
    sys.exit('v4.2 registered outputs do not match their published MD5.')
import run_v42_prereg as R42                # verifies v4.1b ... v3.2 and the frozen modules
from run_v42_prereg import B, R33, R35, set_state, state_ok, identity_l0, cell
print(f"v4.2 runner verified (MD5 {R42_MD5}).", flush=True)

# ── Pre-registered parameters ──
K_GRID = (0.25, 0.5, 1.0, 1.5)
XS = (0, 100)
VARIANT = 'L0'
EVAL_SEEDS = list(range(1100, 1200))
CAL_SEEDS = list(range(1200, 1250))
PILOT_SEEDS, PILOT_CAL = list(range(1300, 1308)), list(range(1310, 1314))
EARLIER = set(range(50, 1050)) | set(range(1300, 1314))
FLOOR = B.FLOOR
N_BOOT = 200
BOOT_SEED = 43201
BOOT_CELLS = ((0.25, 100), (0.5, 100), (1.0, 100), (1.0, 0))
G0_SEEDS = (900, 901, 902)
G0_KS = (0.25, 1.0)
G2_TOL = 0.05                               # toy-noise scale of the statistic (pilot: max 0.029)
M2_PSEUDO = 7.0
GOF_MIN_N = 20
ENV = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
           platform=platform.platform())


def D(v):
    return round(float(v), 10)


def counts(events, selected):
    """Unweighted candidate counts [near, far] x 7 mass bins (same near rule as the templates)."""
    distance = np.abs(events['zm'][:, None] - B.endcap_sim.DISK_Z)
    near = np.any(distance <= B.endcap_sim.DISK_HW + 2 * events['sz'][:, None], axis=1)
    return np.array([np.histogram(1000 * events['m'][selected & c], bins=B.MASS_EDGES)[0] for c in (near, ~near)])


def calibrate_seed(j, ks=K_GRID, xs=XS):
    return R42.calibrate_seed(j, ks, xs)


def template_seed(i, thresholds, ks=K_GRID, xs=XS):
    """As R42.template_seed, plus unweighted background counts after and before the cut."""
    set_state(VARIANT)
    ctx = R33.make_context(i)
    out = dict(seed=i, identity_l0=bool(identity_l0(ctx)), cells={})
    for k in ks:
        for x in xs:
            tc, sig, lc, ls = R42._arrays(ctx, k, x)
            t = thresholds[cell(k, x)]
            ms, mb = sig['base'] & np.isfinite(ls) & (ls >= t), tc['base'] & np.isfinite(lc) & (lc >= t)
            sc, bc = B.mass_histograms(sig, ms), B.mass_histograms(tc, mb)
            sa, ba = B.mass_histograms(sig, sig['base']), B.mass_histograms(tc, tc['base'])
            nc, na = counts(tc, mb), counts(tc, tc['base'])
            out['cells'][cell(k, x)] = dict(
                t=t, s_cut=sc.tolist(), b_cut=bc.tolist(), s_all=sa.tolist(), b_all=ba.tolist(),
                n_cut=nc.tolist(), n_all=na.tolist(),
                near_frac_sig=R42.near_fraction(sig, sig['base']),
                subset_ok=bool(np.all(sc <= sa + 1e-7) and np.all(bc <= ba + 1e-7) and np.all(nc <= na)),
                finite=bool(np.all(np.isfinite(sc)) and np.all(np.isfinite(bc))))
            if not state_ok(VARIANT):
                raise B.StateError(f'state changed during seed {i}')
    out['state_ok'] = True
    return out


# ── background model and statistic ──
def model_background(b_all, n_cut, n_all):
    """B_c,b = eps_c * Bbar_all_c,b with eps_c = (n_cut_c + 1/2)/(n_all_c + 1)."""
    eps = (np.asarray(n_cut).sum(axis=1) + 0.5) / (np.asarray(n_all).sum(axis=1) + 1.0)
    return eps[:, None] * np.asarray(b_all, float), eps


def null_background(bm, s):
    """Total model background per bin, split between near and far in proportion to the signal."""
    s = np.asarray(s, float)
    tot = s.sum(axis=0)
    if np.any(tot <= 0) or np.any(s <= 0):
        return None
    return bm.sum(axis=0)[None, :] * s / tot[None, :]


def ul_model(s, bm):
    s, bm = np.asarray(s, float), np.asarray(bm, float)
    if np.any(bm <= 0):
        return dict(single=None, joint=None)
    return dict(single=B.safe_limit(s.sum(axis=0), bm.sum(axis=0)), joint=B.safe_limit(s, bm))


def ratio(u):
    return None if u['single'] is None or u['joint'] is None else u['joint'] / u['single']


def model_background_m2(b_all, n_cut, n_all, a=M2_PSEUDO):
    """Sensitivity variant M2 (reported, no prediction): same eps_c, but the shape is taken from the
    pooled cut counts smoothed towards the uncut shape with a pseudo-counts:
    shape_c,b = (n_cut_c,b + a f_c,b) / (n_cut_c + a), f_c,b = n_all_c,b / n_all_c."""
    nc, na, ba = np.asarray(n_cut, float), np.asarray(n_all, float), np.asarray(b_all, float)
    eps = (nc.sum(axis=1) + 0.5) / (na.sum(axis=1) + 1.0)
    f = na / na.sum(axis=1, keepdims=True)
    shape = (nc + a * f) / (nc.sum(axis=1, keepdims=True) + a)
    return eps[:, None] * ba.sum(axis=1, keepdims=True) * shape


def model_ratios(s, b_all, n_cut, n_all, full=True):
    """R_cat with the model background; with full=True also R_null' and the M2 variant."""
    bm, eps = model_background(b_all, n_cut, n_all)
    u = ul_model(s, bm)
    r = ratio(u)
    if not full:
        return dict(R_cat=r)
    bn = null_background(bm, s)
    rn = None if bn is None else ratio(ul_model(s, bn))
    r2 = ratio(ul_model(s, model_background_m2(b_all, n_cut, n_all)))
    return dict(R_cat=r, R_null=rn, D=None if r is None or rn is None else rn - r,
                R_cat_M2=r2, UL_joint=u['joint'], eps=eps.tolist(), B_model_total=float(bm.sum()))


def shape_gof(n_cut, n_all):
    """Per category: G-test of the pooled cut counts against the uncut shape (dof 6).
    Returns [p_near, p_far]; None where the pooled cut count is below GOF_MIN_N."""
    out = []
    for nc, na in zip(np.asarray(n_cut, float), np.asarray(n_all, float)):
        N = nc.sum()
        if N < GOF_MIN_N:
            out.append(None); continue
        exp = N * na / na.sum()
        m = nc > 0
        G = 2.0 * float(np.sum(nc[m] * np.log(nc[m] / exp[m])))
        out.append(float(chi2.sf(G, len(nc) - 1)))
    return out


def _task(a):
    kind, i, extra = a
    if kind == 'cal':
        return calibrate_seed(i, *extra) if extra else calibrate_seed(i)
    if kind == 'tpl':
        return template_seed(i, *extra)
    if kind == 'model':
        return model_ratios(*extra)
    if kind == 'boot':
        return model_ratios(*extra, full=False)
    if kind == 'floor':
        s, b = extra
        u = B.ul_pair(np.array(s), np.array(b), FLOOR)
        n = B.ul_pair(np.array(s), np.zeros_like(np.array(b)), FLOOR)
        return dict(R_cat=B.ratio(u), R_null=B.ratio(n))
    if kind == 'released':
        s, bm = extra
        return ul_model(s, bm)
    raise KeyError(kind)


def pmap(tasks):
    try:
        with mp.get_context('spawn').Pool(min(os.cpu_count() or 1, 8)) as p:
            return p.map(_task, tasks)
    except B.StateError as e:
        json.dump(dict(error=str(e)), open(os.path.join(_DIR, 'v43_state_failure.json'), 'w'), indent=1)
        print(f'STATE FAILURE ({e}); run stopped.', flush=True)
        sys.exit(2)


def avg(tpl, key, c, idx=None):
    a = np.array([r['cells'][c][key] for r in tpl], float)
    return a.mean(axis=0) if idx is None else a[idx].mean(axis=0)


def tot(tpl, key, c, idx=None):
    a = np.array([r['cells'][c][key] for r in tpl], float)
    return a.sum(axis=0) if idx is None else a[idx].sum(axis=0)


# ── gates ──
def g0_closure():
    """v4.2 per-seed templates (s_cut, b_cut, s_all, b_all) reproduced bit for bit at k = 0.25 and 1."""
    ref = {}
    for r in csv.DictReader(open(os.path.join(_DIR, 'v42_prereg_templates.csv'))):
        if int(r['seed']) in G0_SEEDS and float(r['k']) in G0_KS:
            ref[(int(r['seed']), float(r['k']), int(r['x']), r['quantity'], r['category'])] = \
                [float(r[f'bin{q}']) for q in range(7)]
    thr42 = json.load(open(os.path.join(_DIR, 'v42_prereg_results.json')))['analysis']['thresholds']
    thr = {cell(k, x): thr42[cell(k, x)] for k in G0_KS for x in XS}
    tpl = pmap([('tpl', i, (thr, G0_KS, XS)) for i in G0_SEEDS])
    n = bad = 0
    for o in tpl:
        for k in G0_KS:
            for x in XS:
                cc = o['cells'][cell(k, x)]
                for q in ('s_cut', 'b_cut', 's_all', 'b_all'):
                    for kc, cat in enumerate(('near', 'far')):
                        for got, exp in zip(cc[q][kc], ref[(o['seed'], k, x, q, cat)]):
                            n += 1
                            bad += got != exp
    n_exp = len(G0_SEEDS) * len(G0_KS) * len(XS) * 4 * 2 * 7
    ok = n == n_exp and bad == 0 and all(o['identity_l0'] for o in tpl)
    return dict(passed=bool(ok), n_values=n, n_mismatches=int(bad), seeds=list(G0_SEEDS), ks=list(G0_KS))


def g1_check(cal, tpl, thresholds, eval_seeds, cal_seeds, registered):
    c = dict(
        seeds_disjoint=not (set(eval_seeds) & set(cal_seeds))
        and (not registered or not ((set(eval_seeds) | set(cal_seeds)) & EARLIER)),
        thresholds_defined=all(t is not None and not np.isnan(t) for t in thresholds.values()),
        worker_state=all(r['state_ok'] for r in cal + tpl),
        identity_l0=all(r['identity_l0'] for r in tpl),
        subset=all(v['subset_ok'] for r in tpl for v in r['cells'].values()),
        finite=all(v['finite'] for r in tpl for v in r['cells'].values()),
        base_filled=all(np.all(avg(tpl, 'b_all', cell(k, x)) > 0) for k in K_GRID for x in XS),
        complete=sorted(r['seed'] for r in tpl) == sorted(eval_seeds)
        and all(len(r['cells']) == len(K_GRID) * len(XS) for r in tpl))
    return dict(passed=all(c.values()), checks=c)


def g2_check(res):
    """Statistic closure: R_null' = 1 within G2_TOL in every cell."""
    v = {c: r['R_null'] for c, r in res['cells'].items()}
    ok = all(t is not None and D(abs(t - 1)) < G2_TOL for t in v.values())
    return dict(passed=bool(ok), values=v, tol=G2_TOL)


# ── analysis ──
def analyse(tpl, n_boot):
    res = dict(cells={}, bootstrap={})
    jobs, keys = [], []
    for k in K_GRID:
        for x in XS:
            c = cell(k, x)
            s, b, ba = avg(tpl, 's_cut', c), avg(tpl, 'b_cut', c), avg(tpl, 'b_all', c)
            sa = avg(tpl, 's_all', c)
            nc, na = tot(tpl, 'n_cut', c), tot(tpl, 'n_all', c)
            jobs.append(('model', None, (s.tolist(), ba.tolist(), nc.tolist(), na.tolist()))); keys.append(('model', c))
            jobs.append(('floor', None, (s.tolist(), b.tolist()))); keys.append(('floor', c))
            jobs.append(('released', None, (sa.tolist(), ba.tolist()))); keys.append(('released', c))
            nf = [r['cells'][c]['near_frac_sig'] for r in tpl]
            res['cells'][c] = dict(k=k, x=x, threshold=tpl[0]['cells'][c]['t'],
                                   S_near=float(s[0].sum()), S_far=float(s[1].sum()),
                                   B_raw_near=float(b[0].sum()), B_raw_far=float(b[1].sum()),
                                   n_cut=nc.sum(axis=1).astype(int).tolist(), n_all=na.sum(axis=1).astype(int).tolist(),
                                   near_frac_sig_base=float(np.mean([v for v in nf if v is not None])),
                                   shape_gof_p=shape_gof(nc, na))
    rng = np.random.default_rng(BOOT_SEED)
    n = len(tpl)
    boot_idx = [rng.integers(0, n, n) for _ in range(n_boot)]
    for k, x in BOOT_CELLS:
        c = cell(k, x)
        for j, idx in enumerate(boot_idx):
            jobs.append(('boot', None, (avg(tpl, 's_cut', c, idx).tolist(), avg(tpl, 'b_all', c, idx).tolist(),
                                         tot(tpl, 'n_cut', c, idx).tolist(), tot(tpl, 'n_all', c, idx).tolist())))
            keys.append(('boot', c, j))
    out = pmap(jobs)
    boots = {}
    for key, u in zip(keys, out):
        if key[0] == 'model':
            res['cells'][key[1]].update(R_cat=u['R_cat'], R_null=u['R_null'], D=u['D'], eps=u['eps'],
                                        UL_joint=u['UL_joint'], R_cat_M2=u['R_cat_M2'],
                                        B_model_total=u['B_model_total'])
        elif key[0] == 'floor':
            res['cells'][key[1]].update(R_cat_floor=u['R_cat'], R_null_floor=u['R_null'])
        elif key[0] == 'released':
            res['cells'][key[1]]['UL_joint_released'] = u['joint']
        else:
            boots.setdefault(key[1], []).append(u)
    for c, r in boots.items():
        rc = [u['R_cat'] for u in r]
        okr = np.array([t for t in rc if t is not None])
        nf = len(rc) - len(okr)
        usable = nf <= B.MAX_BOOT_FAIL and len(okr) > 1
        res['bootstrap'][c] = dict(n=len(r), n_failed=nf,
                                   R_lo95=float(np.percentile(okr, 2.5)) if usable else None,
                                   R_hi95=float(np.percentile(okr, 97.5)) if usable else None,
                                   R_median=float(np.median(okr)) if usable else None, R_draws=rc)
    # released diagnostic: joint UL with the cut (model) over joint UL without the cut
    for c, r in res['cells'].items():
        r['R_released'] = None if r['UL_joint_released'] is None or r['UL_joint'] is None \
            else r['UL_joint_released'] / r['UL_joint']
    return res


PREDICTIONS = [
    ('C1', 'Core (primary)', 'Without a floor, the fine-resolution gain survives at the overlay',
     'paired-bootstrap 95% upper bound of R_cat(k, 100) < 1 for k = 0.25 and k = 0.5 (model background)'),
    ('C2', 'Core', 'The gain shrinks as the resolution worsens',
     'R_cat(0.25, 100) < R_cat(1, 100) < R_cat(1.5, 100)'),
    ('C3', 'Core', 'No category information at k = 1.5',
     '|1 - R_cat(1.5, x)| < 0.05 for x = 0 and x = 100'),
    ('C4', 'Core', 'At the toy resolution the overlay gain is resolved without a floor',
     'paired-bootstrap 95% upper bound of R_cat(1, 100) < 1'),
    ('S1', 'Secondary', 'Without overlay the toy-resolution gain is not resolved',
     'paired-bootstrap 95% upper bound of R_cat(1, 0) >= 1'),
    ('S2', 'Secondary', 'Where the cut leaves real background, model and floor agree',
     '|R_cat(1, 100) - R_cat_floor(1, 100)| < 0.03'),
    ('S3', 'Secondary', 'The cut does not sculpt the mass shape at the toy resolution',
     'shape G-test p >= 0.01 in both categories at (1, 0) and (1, 100)'),
    ('D1', 'Diagnostic', 'Releasing the full-tag cut weakens the joint limit',
     'UL_joint(released)/UL_joint(cut) > 1 in every cell'),
]
CORE = ('C1', 'C2', 'C3', 'C4')


def _eval_one(pid, res):
    C, BT = res['cells'], res['bootstrap']
    R = lambda k, x: D(C[cell(k, x)]['R_cat'])
    hi = lambda k, x: D(BT[cell(k, x)]['R_hi95'])
    if pid == 'C1':
        v = [hi(0.25, 100), hi(0.5, 100)]; return v, all(t < 1 for t in v)
    if pid == 'C2':
        v = [R(0.25, 100), R(1, 100), R(1.5, 100)]; return v, v[0] < v[1] < v[2]
    if pid == 'C3':
        v = [R(1.5, 0), R(1.5, 100)]; return v, all(D(abs(1 - t)) < 0.05 for t in v)
    if pid == 'C4':
        v = hi(1, 100); return v, v < 1
    if pid == 'S1':
        v = hi(1, 0); return v, v >= 1
    if pid == 'S2':
        a, b = R(1, 100), D(C[cell(1, 100)]['R_cat_floor']); return [a, b], D(abs(a - b)) < 0.03
    if pid == 'S3':
        v = C[cell(1, 0)]['shape_gof_p'] + C[cell(1, 100)]['shape_gof_p']
        return [D(t) for t in v], all(t >= 0.01 for t in v)
    if pid == 'D1':
        v = [D(C[cell(k, x)]['R_released']) for k in K_GRID for x in XS]; return v, all(t > 1 for t in v)
    raise KeyError(pid)


def evaluate(res, gates_ok):
    out = []
    for pid, tier, desc, crit in PREDICTIONS:
        p = dict(id=pid, tier=tier, description=desc, criterion=crit)
        if not gates_ok:
            p.update(value=None, status='NOT EVALUATED'); out.append(p); continue
        try:
            val, ok = _eval_one(pid, res)
        except TypeError:
            p.update(value=None, status='NOT EVALUABLE'); out.append(p); continue
        p.update(value=val, status='CONFIRMED' if ok else 'REFUTED'); out.append(p)
    return out


def verdict(gates, preds):
    if not all(g['passed'] for g in gates.values()):
        return 'NOT EVALUATED (gate failure)'
    st = {p['id']: p['status'] for p in preds}
    if not st:
        return 'NO PREDICTIONS'
    if any(st[c] == 'NOT EVALUABLE' for c in CORE):
        return 'INDETERMINATE'
    if st['C1'] != 'CONFIRMED':
        return 'NOT SUPPORTED'
    if all(st[c] == 'CONFIRMED' for c in CORE):
        return 'SUPPORTED'
    return 'PARTIAL'


def run(eval_seeds, cal_seeds, n_boot, closure_file, registered):
    t0 = time.time()
    g0 = g0_closure()
    print(f"G0 (v4.2 templates, {g0['n_values']} values): {'PASS' if g0['passed'] else 'FAIL'}; "
          f"mismatches {g0['n_mismatches']}", flush=True)
    if closure_file:
        json.dump(dict(g0=g0, runtime_s=round(time.time() - t0, 1), environment=ENV),
                  open(os.path.join(_DIR, closure_file), 'w'), indent=1)
    if not g0['passed']:
        print('Closure failed: no calibration or evaluation seed is run. Verdict NOT EVALUATED (gate failure).',
              flush=True)
        sys.exit(2)
    cal = pmap([('cal', j, None) for j in cal_seeds])
    thresholds = {c: float(statistics.median_low([-np.inf if r['t'][c] is None else r['t'][c] for r in cal]))
                  for c in (cell(k, x) for k in K_GRID for x in XS)}
    print(f"Calibrated thresholds (median_low over {len(cal_seeds)} seeds): {thresholds}", flush=True)
    tpl = pmap([('tpl', i, (thresholds,)) for i in eval_seeds])
    g1 = g1_check(cal, tpl, thresholds, eval_seeds, cal_seeds, registered)
    res = analyse(tpl, n_boot) if g1['passed'] else None
    g2 = g2_check(res) if res else dict(passed=False, values=None, tol=G2_TOL)
    gates = dict(g0=g0, g1=g1, g2=g2)
    if res:
        res['thresholds'] = thresholds
        res['calibration_t'] = {r['seed']: r['t'] for r in cal}
    preds = evaluate(res, all(g['passed'] for g in gates.values()))
    return tpl, res, preds, verdict(gates, preds), gates, round(time.time() - t0, 1)


def write_outputs(prefix, tpl, res, preds, verd, gates, runtime, seeds):
    with open(os.path.join(_DIR, f'{prefix}_templates.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['seed', 'k', 'x', 'threshold', 'quantity', 'category'] + [f'bin{q}' for q in range(7)])
        for r in sorted(tpl, key=lambda r: r['seed']):
            for c, v in r['cells'].items():
                k, x = c.split(',')
                for q in ('s_cut', 'b_cut', 's_all', 'b_all', 'n_cut', 'n_all'):
                    for kc, cat in enumerate(('near', 'far')):
                        w.writerow([r['seed'], k, x, v['t'], q, cat] + [repr(float(t)) for t in v[q][kc]])
    with open(os.path.join(_DIR, f'{prefix}_prediction_scorecard.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['ID', 'Tier', 'Description', 'Criterion', 'Value', 'Status'])
        for p in preds:
            w.writerow([p['id'], p['tier'], p['description'], p['criterion'], json.dumps(p['value']), p['status']])
        w.writerow(['OVERALL', '', 'Overall verdict', '', '', verd])
    json.dump(dict(config=dict(k_grid=K_GRID, xs=XS, variant=VARIANT, seeds=seeds, n_toys=B.N_TOYS,
                               toy_seed=B.TOY_SEED, n_boot=N_BOOT, boot_seed=BOOT_SEED, boot_cells=BOOT_CELLS,
                               g2_tol=G2_TOL, gof_min_n=GOF_MIN_N, prereg_doi='10.5281/zenodo.25652702'),
                   gates=gates, analysis=res, predictions=preds, overall_verdict=verd, runtime_s=runtime,
                   environment=ENV),
              open(os.path.join(_DIR, f'{prefix}_results.json'), 'w'), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--closure', action='store_true')
    ap.add_argument('--pilot', action='store_true')
    ap.add_argument('--smoke', action='store_true')
    a = ap.parse_args()
    if a.closure:
        t0 = time.time()
        g0 = g0_closure()
        json.dump(dict(g0=g0, runtime_s=round(time.time() - t0, 1), environment=ENV),
                  open(os.path.join(_DIR, 'v43_prefreeze_closure.json'), 'w'), indent=1)
        print(f"G0: {'PASS' if g0['passed'] else 'FAIL'} ({g0['n_values']} values, {g0['n_mismatches']} mismatches); "
              f"{time.time() - t0:.1f} s", flush=True)
        return
    if a.pilot:
        tpl, res, preds, verd, gates, rt = run(PILOT_SEEDS, PILOT_CAL, 50, None, False)
        write_outputs('v43_pilot', tpl, res, preds, verd, gates, rt, dict(eval=PILOT_SEEDS, cal=PILOT_CAL))
        print(f"Pilot done ({rt:.0f} s); pilot verdict (not registered): {verd}", flush=True)
        return
    if a.smoke:
        tpl, res, preds, verd, gates, rt = run([0, 1, 2, 3], [4, 5], 2, None, False)
        ok = gates['g0']['passed'] and gates['g1']['passed'] and res is not None
        print(f"Smoke test (seeds 0-3, calibration 4-5, 2 bootstrap draws; {rt:.0f} s): {'PASS' if ok else 'FAIL'}",
              flush=True)
        return
    tpl, res, preds, verd, gates, rt = run(EVAL_SEEDS, CAL_SEEDS, N_BOOT, 'v43_registered_closure.json', True)
    write_outputs('v43_prereg', tpl, res, preds, verd, gates, rt, dict(eval=[1100, 1199], cal=[1200, 1249]))
    print(f"Verdict {verd}; {rt:.0f} s", flush=True)


if __name__ == '__main__':
    main()
