#!/usr/bin/env python3
"""ALP-ttbar Toy MC v4.2 pre-registered runner.

Vertex-resolution scan of the v4.1b near/far material categories (DOI 10.5281/zenodo.25548836)
in the simplified LHCb VELO geometry of v4.0, fit-term variant L0.

The scan multiplies the per-event longitudinal resolution of every candidate by a factor k
and re-scales its measured residual with the same normal draw:

    sigma_z -> k * sigma_z,     z_m -> z_true + k * (z_m - z_true)

before the pile-up overlay, the material tag, the trim and the near/far assignment, so one
sigma_z is used everywhere. k = 1 is the published v4.1b toy (median sigma_z = 1.00 mm), so
k is quoted as an equivalent sigma_z in mm. Points with k > 2.8 lie beyond the value at which the
near window (half-width + 2 sigma_z) reaches half the module spacing (6.25 mm): there the
categories are expected to collapse. This is a toy sensitivity scan, NOT a VELO-like
resolution: for this signal the free two-track vertex resolution in the VELO is tens of mm.

R_null(k, x) is R_cat for the same signal templates with the background set to zero, so that every
bin is the floor: the ratio the floor rule alone produces for that signal split (the floor
artefact found in v4.1b). A category gain counts as information only where R_cat lies below it.

Modes
  --closure   G0: k = 1 per-seed templates of v4.1b (seeds 700-704, published thresholds) reproduced
              exactly from v41b_prereg_templates.csv; writes v42_prefreeze_closure.json
  --pilot     exploratory pilot on seeds 860-867 (calibration 870-873); writes v42_pilot_results.json
  --smoke     pass/fail only, on unregistered seeds 0-3 (calibration 4-5), two bootstrap draws
  (none)      registered run: G0, then calibration seeds 1000-1049 and evaluation seeds 900-999.

No registered seed (900-1049) is read before the pre-registration is published.
"""
import os, sys, json, csv, time, hashlib, argparse, statistics, platform
import numpy as np
import scipy
import multiprocessing as mp

_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)


def _md5(f):
    return hashlib.md5(open(os.path.join(_DIR, f), 'rb').read()).hexdigest()


R41B_MD5 = '703a0e7d45e8271d48a32dd78b43206d'
TPL41B_MD5 = 'e87c62eaf9baefc1795e8a3ed482850c'
if _md5('run_v41b_prereg.py') != R41B_MD5:
    sys.exit('run_v41b_prereg.py does not match the published v4.1b runner (MD5).')
if _md5('v41b_prereg_templates.csv') != TPL41B_MD5:
    sys.exit('v41b_prereg_templates.csv does not match the published v4.1b output (MD5).')
import run_v41b_prereg as B                 # verifies v4.1 ... v3.2 and the frozen modules
from run_v41b_prereg import R33, R35, set_state, state_ok, identity_l0, variant_ctx
print(f"v4.1b runner verified (MD5 {R41B_MD5}).", flush=True)

# ── Pre-registered parameters ──
K_GRID = (0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 4.0)
K_COLLAPSE = 4.0
XS = (0, 100)
VARIANT = 'L0'
EVAL_SEEDS = list(range(900, 1000))
CAL_SEEDS = list(range(1000, 1050))
PILOT_SEEDS, PILOT_CAL = list(range(860, 868)), list(range(870, 874))
EARLIER = set(range(50, 874))               # v3.5 ... v4.1b (50-849) and the v4.2 pilot (860-873)
FLOOR = B.FLOOR                             # 0.05
FLOOR_SENS = B.FLOOR_SENS                   # 0.02, 0.10
N_BOOT = 200
BOOT_SEED = 42201
BOOT_CELLS = ((0.25, 100), (0.5, 100), (1.0, 100), (1.0, 0))
G0_SEEDS = list(range(700, 705))
G0_THRESHOLDS = {0: 9.0, 100: 8.0}          # published v4.1b calibrated thresholds, L0
HALF_SPACING = 6.25
ENV = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
           platform=platform.platform())


def D(v):
    return round(float(v), 10)


def cell(k, x):
    return f'{k:g},{x}'


# ── the resolution scale ──
def scale_sample(s, k):
    """sigma_z -> k sigma_z and z_m -> z + k (z_m - z); k = 1 returns the sample unchanged."""
    if k == 1.0:
        return s
    d = dict(s)
    d['sz'] = k * s['sz']
    d['zm'] = s['z'] + k * (s['zm'] - s['z'])
    return d


def scale_ctx(ctx, k):
    if k == 1.0:
        return ctx
    c = dict(ctx)
    c['conv'], c['sig'] = scale_sample(ctx['conv'], k), scale_sample(ctx['sig'], k)
    return c


def _arrays(ctx, k, x):
    """L0 tag arrays at resolution scale k. tau0 (fit-noise scale) stays the seed's k = 1 value."""
    if not set_state(VARIANT):
        raise B.StateError(f'worker {os.getpid()}: state mismatch')
    conv, sig, lc, ls, _, _, rem, _ = R35.tag_arrays('M', variant_ctx(scale_ctx(ctx, k), VARIANT), x)
    return R35.trimmed(conv, rem), sig, lc, ls


def near_fraction(events, mask):
    distance = np.abs(events['zm'][:, None] - B.endcap_sim.DISK_Z)
    near = np.any(distance <= B.endcap_sim.DISK_HW + 2 * events['sz'][:, None], axis=1)
    w = events['w'][mask]
    return float(w[near[mask]].sum() / w.sum()) if w.sum() > 0 else None


def calibrate_seed(j, ks=K_GRID, xs=XS):
    set_state(VARIANT)
    ctx = R33.make_context(j)
    out = dict(seed=j, t={})
    for k in ks:
        for x in xs:
            tc, sig, lc, ls = _arrays(ctx, k, x)
            out['t'][cell(k, x)] = R35.scan1(sig, tc, ls, lc)['t']
    out['state_ok'] = bool(state_ok(VARIANT))
    return out


def template_seed(i, thresholds, ks=K_GRID, xs=XS):
    set_state(VARIANT)
    ctx = R33.make_context(i)
    out = dict(seed=i, identity_l0=bool(identity_l0(ctx)), cells={})
    for k in ks:
        for x in xs:
            tc, sig, lc, ls = _arrays(ctx, k, x)
            t = thresholds[cell(k, x)]
            ms, mb = sig['base'] & np.isfinite(ls) & (ls >= t), tc['base'] & np.isfinite(lc) & (lc >= t)
            sc, bc = B.mass_histograms(sig, ms), B.mass_histograms(tc, mb)
            sa, ba = B.mass_histograms(sig, sig['base']), B.mass_histograms(tc, tc['base'])
            out['cells'][cell(k, x)] = dict(
                t=t, s_cut=sc.tolist(), b_cut=bc.tolist(), s_all=sa.tolist(), b_all=ba.tolist(),
                near_frac_sig=near_fraction(sig, sig['base']),
                subset_ok=bool(np.all(sc <= sa + 1e-7) and np.all(bc <= ba + 1e-7)),
                finite=bool(np.all(np.isfinite(sc)) and np.all(np.isfinite(bc))))
            if not state_ok(VARIANT):
                raise B.StateError(f'state changed during seed {i}')
    out['state_ok'] = True
    return out


def _task(a):
    kind, i, extra = a
    if kind == 'cal':
        return calibrate_seed(i, *extra) if extra else calibrate_seed(i)
    if kind == 'tpl':
        return template_seed(i, *extra)
    if kind == 'ul':
        s, b, floor = extra
        return B.ul_pair(np.array(s), np.array(b), floor)
    raise KeyError(kind)


def pmap(tasks):
    try:
        with mp.get_context('spawn').Pool(min(os.cpu_count() or 1, 8)) as p:
            return p.map(_task, tasks)
    except B.StateError as e:
        json.dump(dict(error=str(e)), open(os.path.join(_DIR, 'v42_state_failure.json'), 'w'), indent=1)
        print(f'STATE FAILURE ({e}); run stopped.', flush=True)
        sys.exit(2)


def average(per_seed, key, c, idx=None):
    a = np.array([r['cells'][c][key] for r in per_seed], float)
    return a.mean(axis=0) if idx is None else a[idx].mean(axis=0)


# ── gate G0 ──
def g0_closure():
    """k = 1: the v4.1b per-seed L0 templates (seeds 700-704, thresholds 9 and 8) are reproduced
    bit for bit from the published v41b_prereg_templates.csv (published as repr floats)."""
    ref = {}
    for r in csv.DictReader(open(os.path.join(_DIR, 'v41b_prereg_templates.csv'))):
        if r['variant'] == 'L0' and int(r['seed']) in G0_SEEDS:
            ref[(int(r['seed']), int(r['x']), r['quantity'], r['category'])] = [float(r[f'bin{q}']) for q in range(7)]
    thr = {cell(1.0, x): G0_THRESHOLDS[x] for x in XS}
    tpl = pmap([('tpl', i, (thr, (1.0,), XS)) for i in G0_SEEDS])
    n = bad = 0
    for o in tpl:
        for x in XS:
            c = o['cells'][cell(1.0, x)]
            for q in ('s_cut', 'b_cut', 's_all', 'b_all'):
                for kc, cat in enumerate(('near', 'far')):
                    for got, exp in zip(c[q][kc], ref[(o['seed'], x, q, cat)]):
                        n += 1
                        bad += got != exp
    n_exp = len(G0_SEEDS) * len(XS) * 4 * 2 * 7
    ok = n == n_exp and bad == 0 and all(o['identity_l0'] for o in tpl)
    return dict(passed=bool(ok), n_values=n, n_mismatches=int(bad), seeds=G0_SEEDS, thresholds=G0_THRESHOLDS)


def g1_check(cal, tpl, thresholds, eval_seeds, cal_seeds, registered):
    c = dict(
        seeds_disjoint=not (set(eval_seeds) & set(cal_seeds))
        and (not registered or not ((set(eval_seeds) | set(cal_seeds)) & EARLIER)),
        thresholds_defined=all(t is not None and not np.isnan(t) for t in thresholds.values()),
        worker_state=all(r['state_ok'] for r in cal + tpl),
        identity_l0=all(r['identity_l0'] for r in tpl),
        subset=all(v['subset_ok'] for r in tpl for v in r['cells'].values()),
        finite=all(v['finite'] for r in tpl for v in r['cells'].values()),
        complete=sorted(r['seed'] for r in tpl) == sorted(eval_seeds)
        and all(len(r['cells']) == len(K_GRID) * len(XS) for r in tpl))
    return dict(passed=all(c.values()), checks=c)


# ── analysis ──
def analyse(tpl, n_boot):
    res = dict(cells={}, bootstrap={})
    jobs, keys = [], []
    for k in K_GRID:
        for x in XS:
            c = cell(k, x)
            s, b = average(tpl, 's_cut', c), average(tpl, 'b_cut', c)
            sa, ba = average(tpl, 's_all', c), average(tpl, 'b_all', c)
            for fl in (FLOOR,) + FLOOR_SENS:
                jobs.append(('ul', None, (s.tolist(), b.tolist(), fl))); keys.append(('cut', c, fl))
            jobs.append(('ul', None, (sa.tolist(), ba.tolist(), FLOOR))); keys.append(('released', c))
            jobs.append(('ul', None, (s.tolist(), np.zeros_like(b).tolist(), FLOOR))); keys.append(('null', c))
            nf = [r['cells'][c]['near_frac_sig'] for r in tpl]
            res['cells'][c] = dict(k=k, x=x, threshold=tpl[0]['cells'][c]['t'],
                                   S_near=float(s[0].sum()), S_far=float(s[1].sum()),
                                   B_near_raw=float(b[0].sum()), B_far_raw=float(b[1].sum()),
                                   n_bins_floored=int((b < FLOOR).sum()),
                                   near_frac_sig_base=float(np.mean([v for v in nf if v is not None])),
                                   floors={})
    rng = np.random.default_rng(BOOT_SEED)
    n = len(tpl)
    boot_idx = [rng.integers(0, n, n) for _ in range(n_boot)]      # paired over k and x
    for k, x in BOOT_CELLS:
            c = cell(k, x)
            for j, idx in enumerate(boot_idx):
                s, b = average(tpl, 's_cut', c, idx), average(tpl, 'b_cut', c, idx)
                jobs.append(('ul', None, (s.tolist(), b.tolist(), FLOOR))); keys.append(('boot', c, j))
                jobs.append(('ul', None, (s.tolist(), np.zeros_like(b).tolist(), FLOOR))); keys.append(('bnull', c, j))
    out = pmap(jobs)
    boots, bnull = {}, {}
    for key, u in zip(keys, out):
        if key[0] == 'cut':
            r = res['cells'][key[1]]
            entry = dict(UL_single=u['single'], UL_joint=u['joint'], R_cat=B.ratio(u),
                         B_floored_total=u['b_floored_total'])
            r['floors'][str(key[2])] = entry
            if key[2] == FLOOR:
                r.update(UL_single=u['single'], UL_joint=u['joint'], R_cat=B.ratio(u), B_raw_total=u['b_raw_total'])
        elif key[0] == 'released':
            res['cells'][key[1]]['UL_joint_released'] = u['joint']
        elif key[0] == 'null':
            res['cells'][key[1]]['R_null'] = B.ratio(u)
        elif key[0] == 'bnull':
            bnull.setdefault(key[1], []).append(B.ratio(u))
        else:
            boots.setdefault(key[1], []).append(B.ratio(u))
    for c, r in boots.items():
        rn = bnull[c]
        # D = R_null - R_cat in the same replicate (same drawn seeds); a failure of either fit fails the draw
        d = [None if a is None or b is None else b - a for a, b in zip(r, rn)]
        ok = np.array([t for t in r if t is not None])
        okd = np.array([t for t in d if t is not None])
        nf, nfd = len(r) - len(ok), len(d) - len(okd)
        usable = nf <= B.MAX_BOOT_FAIL and len(ok) > 1
        usable_d = nfd <= B.MAX_BOOT_FAIL and len(okd) > 1
        res['bootstrap'][c] = dict(n=len(r), n_failed=nf,
                                   lo95=float(np.percentile(ok, 2.5)) if usable else None,
                                   hi95=float(np.percentile(ok, 97.5)) if usable else None,
                                   median=float(np.median(ok)) if usable else None, draws=r,
                                   D_n_failed=nfd,
                                   D_lo95=float(np.percentile(okd, 2.5)) if usable_d else None,
                                   D_hi95=float(np.percentile(okd, 97.5)) if usable_d else None,
                                   D_median=float(np.median(okd)) if usable_d else None,
                                   null_draws=rn, D_draws=d)
    for c, r in res['cells'].items():
        r['D'] = None if r['R_cat'] is None or r['R_null'] is None else r['R_null'] - r['R_cat']
    for c, r in res['cells'].items():
        r['R_released'] = None if r['UL_joint_released'] is None or r['UL_joint'] is None \
            else r['UL_joint_released'] / r['UL_joint']
    return res


PREDICTIONS = [
    ('C1', 'Core (primary)', 'At the toy resolution the overlay gain exceeds the floor artefact',
     'D = R_null - R_cat recomputed in each bootstrap replicate: 95% lower bound of D(1.0, x = 100) > 0'),
    ('C2', 'Core', 'Finer resolution strengthens the overlay gain',
     'R_cat(0.25, 100) < R_cat(0.5, 100) < R_cat(1.0, 100)'),
    ('C3', 'Core', 'Beyond the degeneracy point the categories lose their separating power',
     'signal near fraction at k = 4.0 (x = 0) > 0.90 and R_cat(4.0, 100) >= R_null(4.0, 100) - 0.02'),
    ('C4', 'Core', 'The k = 1 overlay cell replicates v4.1b on independent seeds',
     '|R_cat(1.0, 100) - 0.8188| < 0.10'),
    ('S1', 'Secondary', 'Finer resolution strengthens the gain without overlay',
     'R_cat(0.25, 0) < R_cat(1.0, 0)'),
    ('S2', 'Secondary', 'Without overlay the k = 1 gain is not resolved from the floor artefact',
     'D recomputed in each bootstrap replicate: 95% lower bound of D(1.0, x = 0) <= 0'),
    ('D1', 'Diagnostic', 'Releasing the full-tag cut weakens the joint limit at every k (x = 100)',
     'UL_joint(released)/UL_joint(cut) > 1 for all k at x = 100'),
]
CORE = ('C1', 'C2', 'C3', 'C4')


def _eval_one(pid, res):
    C, BT = res['cells'], res['bootstrap']
    R = lambda k, x: D(C[cell(k, x)]['R_cat'])
    N0 = lambda k, x: D(C[cell(k, x)]['R_null'])
    hi = lambda k, x: D(BT[cell(k, x)]['hi95'])
    if pid == 'C1':
        lo = D(BT[cell(1.0, 100)]['D_lo95']); return [R(1.0, 100), N0(1.0, 100), lo], lo > 0
    if pid == 'C2':
        a, b, c = R(0.25, 100), R(0.5, 100), R(1.0, 100); return [a, b, c], a < b < c
    if pid == 'C3':
        nf, r, n = D(C[cell(K_COLLAPSE, 0)]['near_frac_sig_base']), R(K_COLLAPSE, 100), N0(K_COLLAPSE, 100)
        return [nf, r, n], nf > 0.90 and r >= n - 0.02
    if pid == 'C4':
        r = R(1.0, 100); return [r, 0.8188], abs(r - 0.8188) < 0.10
    if pid == 'S1':
        a, b = R(0.25, 0), R(1.0, 0); return [a, b], a < b
    if pid == 'S2':
        lo = D(BT[cell(1.0, 0)]['D_lo95']); return [R(1.0, 0), N0(1.0, 0), lo], lo <= 0
    if pid == 'D1':
        val = [D(C[cell(k, 100)]['R_released']) for k in K_GRID]; return val, all(v > 1 for v in val)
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
    print(f"G0 (v4.1b k = 1 templates, {g0['n_values']} values): {'PASS' if g0['passed'] else 'FAIL'}; "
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
    gates = dict(g0=g0, g1=g1)
    res = analyse(tpl, n_boot) if all(g['passed'] for g in gates.values()) else None
    if res:
        res['thresholds'] = thresholds
        res['calibration_t'] = {r['seed']: r['t'] for r in cal}
    preds = evaluate(res, res is not None)
    return tpl, res, preds, verdict(gates, preds), gates, round(time.time() - t0, 1)


def write_outputs(prefix, tpl, res, preds, verd, gates, runtime, seeds):
    with open(os.path.join(_DIR, f'{prefix}_templates.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['seed', 'k', 'x', 'threshold', 'quantity', 'category'] + [f'bin{q}' for q in range(7)])
        for r in sorted(tpl, key=lambda r: r['seed']):
            for c, v in r['cells'].items():
                k, x = c.split(',')
                for q in ('s_cut', 'b_cut', 's_all', 'b_all'):
                    for kc, cat in enumerate(('near', 'far')):
                        w.writerow([r['seed'], k, x, v['t'], q, cat] + [repr(float(t)) for t in v[q][kc]])
    with open(os.path.join(_DIR, f'{prefix}_prediction_scorecard.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['ID', 'Tier', 'Description', 'Criterion', 'Value', 'Status'])
        for p in preds:
            w.writerow([p['id'], p['tier'], p['description'], p['criterion'], json.dumps(p['value']), p['status']])
        w.writerow(['OVERALL', '', 'Overall verdict', '', '', verd])
    json.dump(dict(config=dict(k_grid=K_GRID, xs=XS, variant=VARIANT, seeds=seeds, floor=FLOOR,
                               floor_sens=FLOOR_SENS, n_toys=B.N_TOYS, toy_seed=B.TOY_SEED, n_boot=N_BOOT,
                               boot_seed=BOOT_SEED, boot_cells=BOOT_CELLS, prereg_doi='10.5281/zenodo.25590694'),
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
                  open(os.path.join(_DIR, 'v42_prefreeze_closure.json'), 'w'), indent=1)
        print(f"G0: {'PASS' if g0['passed'] else 'FAIL'} ({g0['n_values']} values, {g0['n_mismatches']} mismatches); "
              f"{time.time() - t0:.1f} s", flush=True)
        return
    if a.pilot:
        tpl, res, preds, verd, gates, rt = run(PILOT_SEEDS, PILOT_CAL, 50, None, False)
        write_outputs('v42_pilot', tpl, res, preds, verd, gates, rt, dict(eval=PILOT_SEEDS, cal=PILOT_CAL))
        print(f"Pilot done ({rt:.0f} s); pilot verdict (not registered): {verd}", flush=True)
        return
    if a.smoke:
        tpl, res, preds, verd, gates, rt = run([0, 1, 2, 3], [4, 5], 2, None, False)
        ok = all(g['passed'] for g in gates.values()) and res is not None
        print(f"Smoke test (seeds 0-3, calibration 4-5, 2 bootstrap draws; {rt:.0f} s): {'PASS' if ok else 'FAIL'}",
              flush=True)
        return
    tpl, res, preds, verd, gates, rt = run(EVAL_SEEDS, CAL_SEEDS, N_BOOT, 'v42_registered_closure.json', True)
    write_outputs('v42_prereg', tpl, res, preds, verd, gates, rt, dict(eval=[900, 999], cal=[1000, 1049]))
    print(f"Verdict {verd}; {rt:.0f} s", flush=True)


if __name__ == '__main__':
    main()
