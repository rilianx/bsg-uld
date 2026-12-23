#!/usr/bin/env python3
"""
Tables of the paper from the results (results/, or the directory given with --results).

usage: tables.py [--results DIR] [main] [loaders] [heterogeneity] [no_cogz] [optimal]    (default: all)

  main           Tables 3 and 5: results of BSG against the RGS of Hessler et al. (2025), with the
                 Wilcoxon signed-rank test and the matched-pairs rank-biserial correlation
  loaders        Table 7: BSG against the randomized loaders (rvcs: R-block, grasp: R-box)
  heterogeneity  Table 8: synthetic instances (b500: BSG, b1: single boxes, b2000, grasp: R-box)
  no_cogz        BSG without the maximum height of the CoG
  optimal        Table 9: gaps with respect to the optima and lower bounds

Volumes in m3. Each run is a directory with <instance>.out (solver) and <instance>.val (validator).
Only the Python standard library is required.
"""
import glob, json, math, os, re, statistics as st, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
SETTINGS = ('paquay', 'adapted', 'one')
VOL = {}
for l in open(os.path.join(ROOT, 'instances', 'uld.csv')):
    f = [x for x in l.strip().split(';') if x]
    if len(f) >= 22: VOL[int(f[21])] = float(f[20]) * 1e-9
RGS = {s: {k: sum(VOL[u['type']] for u in v) for k, v in d.items()}
       for s, d in json.load(open(os.path.join(ROOT, 'hessler', 'hessler2024_ulds.json'))).items() if s in SETTINGS}
_box = {}


def box_volume(instances, k):
    if (instances, k) not in _box:
        rows = [list(map(float, l.split(';')[:3])) for l in open(os.path.join(ROOT, 'instances', instances, k + '.csv')) if l.strip()]
        _box[instances, k] = sum(a * b * c for a, b, c in rows) * 1e-9
    return _box[instances, k]


def load(d, instances='Final_instances'):
    """{instance: dict(vol, ulds, unl (m3), cog, cogz, time, gen, full)} of a run"""
    R = {}
    for f in glob.glob(d + '/*.val'):
        k = os.path.basename(f)[:-4]; txt = open(f[:-4] + '.out').read()
        m = re.search(r'feasible (\d) n_ulds (\d+) (?:unloaded (\d+) )?cost [\d.]+ cog_violations (\d+) cog_z_violations (\d+)', open(f).read())
        assert m and m[1] == '1', f'infeasible solution: {f}'
        U = [(int(t), float(u)) for t, u in re.findall(r'^ULD \d+ type (\d+)[^:]*: boxes \d+ utilization ([\d.]+)%', txt, re.M)]
        s = re.search(r'^stats.*', txt, re.M); s = s[0].split() if s else []
        g = lambda x: float(s[s.index(x) + 1]) if x in s else 0.0
        R[k] = dict(vol=sum(VOL[t] for t, _ in U), ulds=len(U), cog=int(m[4]), cogz=int(m[5]),
                    unl=box_volume(instances, k) - sum(VOL[t] * u / 100 for t, u in U) if int(m[3] or 0) else 0.0,
                    time=float(re.search(r'^n_ulds.* time ([\d.]+)', txt, re.M)[1]),
                    gen=g('t_gen'), search=g('t_search'), full=g('full') / max(1, g('bsg_loads')))
    return R


def runs(pattern, instances='Final_instances'):
    D = sorted(d for d in glob.glob(pattern) if os.path.isdir(d))
    assert D, f'no results in {pattern}'
    return [load(d, instances) for d in D]


def total(R, x): return st.mean(sum(v[x] for v in r.values()) for r in R)
def mean(R, x): return st.mean(v[x] for r in R for v in r.values())
def by_instance(R): return {k: st.mean(r[k]['vol'] for r in R) for k in R[0]}


def paired(a, b):
    """p-value of the Wilcoxon signed-rank test (normal approximation) and rank-biserial correlation
    (positive if a is smaller) of the values a and b of each instance"""
    d = [a[k] - b[k] for k in a]; d = [x for x in d if abs(x) > 1e-6]
    if not d: return 1.0, 0.0
    pos = {}
    for i, x in enumerate(sorted(abs(x) for x in d)): pos.setdefault(round(x, 6), []).append(i + 1)
    w = sum(st.mean(pos[round(abs(x), 6)]) for x in d if x > 0); n = len(d)
    var = n * (n + 1) * (2 * n + 1) / 24 - sum(len(p) ** 3 - len(p) for p in pos.values()) / 48
    return math.erfc(abs(w - n * (n + 1) / 4) / math.sqrt(2 * var)), 1 - 4 * w / (n * (n + 1))


def pct(a, b): return f'{100 * (a / b - 1):+.1f}%'


def main_tables(D):
    for s in SETTINGS:
        g = sum(RGS[s].values()); print(f'\n== {s}: RGS {g:.0f} m3'); M = {}
        for t in ('0.1', '1'):
            R = runs(f'{D}/main/final_{s}_t{t}_r*'); M[t] = m = by_instance(R); p, r = paired(m, RGS[s])
            sd = st.pstdev(sum(v['vol'] for v in x.values()) for x in R)
            print(f"BSG {t:>3s} s: {total(R,'vol'):.0f} +- {sd:.0f} ({pct(total(R,'vol'), g)}), ULDs {total(R,'ulds'):.1f}, unloaded {total(R,'unl'):.1f}, "
                  f"CoG xy {total(R,'cog'):.1f}, z {total(R,'cogz'):.1f}, time {mean(R,'time'):.2f} | p {p:.1e}, r {r:.2f}, "
                  f"median {st.median(100 * (m[k] / RGS[s][k] - 1) for k in m):+.1f}%")
        for n in range(10, 101, 10):
            K = [k for k in M['1'] if k.startswith(f'n{n}s')]; q = lambda x: sum(x[k] for k in K)
            print(f"   |I| = {n:3d}: RGS {q(RGS[s]):.1f}, 0.1 s {pct(q(M['0.1']), q(RGS[s]))}, 1 s {pct(q(M['1']), q(RGS[s]))}, diff {pct(q(M['1']), q(M['0.1']))}")


def loaders(D):
    for s in SETTINGS:
        for red in ('red', 'nored'):
            for t in ('0.1', '1'):
                R = {l: runs(f'{D}/loaders/{s}.{l}.{red}.t{t}.r*') for l in ('bsg', 'rvcs', 'grasp')}; b = by_instance(R['bsg'])
                print(f"\n== {s}, {'with' if red == 'red' else 'without'} reduction, t = {t} s")
                for l, x in R.items():
                    p, r = paired(b, by_instance(x))
                    print(f"{l:6s} {total(x,'vol'):8.0f}, unloaded {total(x,'unl'):.1f}, time {mean(x,'time'):.2f}"
                          + ('' if l == 'bsg' else f" | BSG {pct(total(R['bsg'],'vol'), total(x,'vol'))}, p {p:.1e}, r {r:.2f}"))


def heterogeneity(D):
    for s in ('paquay', 'adapted'):
        for t in ('0.1', '1'):
            print(f'\n== {s}, t = {t} s (difference with respect to b500)')
            R = {m: runs(f'{D}/heterogeneity/{s}.{m}.t{t}.r*', 'synthetic') for m in ('b500', 'b1', 'b2000', 'grasp')}
            for k in (5, 10, 20, 50, 100, None):
                S = {m: [{i: v for i, v in r.items() if k is None or i.startswith(f'k{k}s')} for r in x] for m, x in R.items()}
                b = S['b500']; out = f"{k or 'all':>4} types: {total(b,'vol'):.0f}, ULDs {total(b,'ulds'):.0f}, time {mean(b,'time'):.1f}, full {100*mean(b,'full'):.0f}%, generation {100*total(b,'gen')/(total(b,'gen')+total(b,'search')):.0f}%"
                for m in ('b1', 'b2000', 'grasp'):
                    p, _ = paired(by_instance(S[m]), by_instance(b)); out += f" | {m} {pct(total(S[m],'vol'), total(b,'vol'))} (p {p:.3f})"
                print(out)


def no_cogz(D):
    for s in SETTINGS:
        for t in ('0.1', '1'):
            z, b = runs(f'{D}/no_cogz/{s}.t{t}'), runs(f'{D}/main/final_{s}_t{t}_r*')
            print(f"{s:8s} t = {t:>3s} s: {pct(total(z,'vol'), total(b,'vol'))}, ULDs above the maximum height {total(z,'cogz'):.0f} (with the constraint {total(b,'cogz'):.1f})")


def optimal(D):
    M = [('BSG 0.1 s', 'main/final_paquay_t0.1_r*'), ('R-block 0.1 s', 'loaders/paquay.rvcs.red.t0.1.r*'), ('R-box 0.1 s', 'loaders/paquay.grasp.red.t0.1.r*'),
         ('BSG 1 s', 'main/final_paquay_t1_r*'), ('R-block 1 s', 'loaders/paquay.rvcs.red.t1.r*'), ('R-box 1 s', 'loaders/paquay.grasp.red.t1.r*')]
    R = {n: [{k: v['vol'] for k, v in r.items()} for r in runs(f'{D}/{p}')] for n, p in M}; R['RGS'] = [RGS['paquay']]
    for n in (10, 20):
        B = {}
        for l in open(f'{D}/optimal/bounds_{n}.csv'):
            f = l.strip().split(';')
            if f[0] != 'instance': B[f[0]] = (float(f[1]), float(f[2]))
        O = [k for k, (lb, ub) in B.items() if lb >= ub - .01]; print(f'\n== {n} boxes: {len(O)} of {len(B)} proven optima')
        for m, x in R.items():
            v = st.mean(sum(r[k] for k in O) for r in x); w = st.mean(sum(r[k] for k in B) for r in x)
            print(f"{m:14s} gap {pct(v, sum(B[k][1] for k in O))}, optimal {st.mean(sum(r[k] < B[k][1] + .01 for k in O) for r in x):.1f}, over the lower bounds {pct(w, sum(b[0] for b in B.values()))}")


T = {'main': main_tables, 'loaders': loaders, 'heterogeneity': heterogeneity, 'no_cogz': no_cogz, 'optimal': optimal}
if __name__ == '__main__':
    a = sys.argv[1:]; D = os.path.join(ROOT, 'results')
    if '--results' in a: i = a.index('--results'); D = a[i + 1]; del a[i:i + 2]
    for x in a or T: print(f'\n######## {x}'); T[x](D)
