#!/usr/bin/env python3
"""
Comprobacion de la formulacion MIP del apendice (setting paquay) contra los optimos de optimal_uld.py.

Codifica la formulacion literalmente (con M y con la combinacion de ULDs fija) y la resuelve con CP-SAT:
la combinacion optima debe ser factible, y su solucion pasar el validador, y las tres combinaciones
inmediatamente mas baratas deben ser infactibles. UNKNOWN significa que se agoto el tiempo.

uso: check_mip.py [--time T] [--workers W] [--jobs J] <salida de optimal_uld.py> <instancia.csv> ...
Requiere ortools. Los limites son de tiempo de reloj por combinacion.
"""
import argparse, os, subprocess, sys, tempfile
from multiprocessing import Pool

import optimal_uld as o
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))
ULDS = os.path.join(HERE, '..', 'instances', 'uld.csv')
U = o.read_ulds(); DZ = {int(f[21]): f[7] for f in o.read(ULDS)}


def read_optima(path):
    """instancia -> (combinacion, volumen), solo las que tienen el optimo demostrado"""
    rows = [l.split() for l in open(path) if ' OPTIMA ' in l]
    return {f[0]: ([int(t) for t in f[5].split('+')], float(f[4])) for f in rows}


def model(items, J, tl, workers):
    m = cp_model.CpModel(); n = len(items); I = range(n); JJ = range(len(J)); M = 10000; Mc = 10**8
    B = lambda: m.NewBoolVar(''); q = [int(round(10 * i[3])) for i in items]; F = [i for i in I if items[i][7] == 1]
    O = [o.orientations(i) for i in items]; D = [U[t]['D'] for t in J]
    g = [[B() for _ in JJ] for _ in I]; r = [[B() for _ in O[i]] for i in I]
    pos = [[m.NewIntVar(0, 6100, '') for _ in range(3)] for _ in I]
    l = [[sum(O[i][k][d] * r[i][k] for k in range(len(O[i]))) for d in range(3)] for i in I]
    for i in I:
        m.Add(sum(g[i]) == 1); m.Add(sum(r[i]) == 1)
        for j in JJ:
            for d in range(3): m.Add(pos[i][d] + l[i][d] <= D[j][d] + M * (1 - g[i][j]))
            for a, b, c in U[J[j]]['cuts']:  # a z + b x <= c
                m.Add(b * (pos[i][0] + (l[i][0] if b > 0 else 0)) + a * (pos[i][2] + (l[i][2] if a > 0 else 0)) <= c + Mc * (1 - g[i][j]))
    for j in JJ: m.Add(sum(q[i] * g[i][j] for i in I) <= int(10 * U[J[j]]['cap']))
    pi = {(d, i, k): B() for d in range(3) for i in I for k in I if i != k}
    for (d, i, k), v in pi.items(): m.Add(pos[i][d] + l[i][d] <= pos[k][d] + M * (1 - v))
    for i in I:
        for k in range(i + 1, n):
            for j in JJ: m.Add(sum(pi[d, i, k] + pi[d, k, i] for d in range(3)) >= g[i][j] + g[k][j] - 1)
    for i in I:
        f = B(); m.Add(pos[i][2] <= M * (1 - f))
        for kap in ((0, 0), (0, 1), (1, 0), (1, 1)):
            S = []
            for k in I:
                if k == i or k in F: continue
                b = B(); S.append(b)
                for j in JJ: m.Add(b + g[i][j] <= 1 + g[k][j])
                e = pos[i][2] - pos[k][2] - l[k][2]; m.Add(e <= M * (1 - b)); m.Add(e >= -M * (1 - b))
                for d in (0, 1):
                    p = pos[i][d] + (l[i][d] if kap[d] else 0)
                    m.Add(p >= pos[k][d] - M * (1 - b)); m.Add(p <= pos[k][d] + l[k][d] + M * (1 - b))
            m.Add(f + sum(S) >= 1)
    for k in F:
        for i in I:
            if i == k: continue
            v = B(); m.Add(pos[i][2] >= pos[k][2] + l[k][2] + 1 - M * (1 - v))
            for j in JJ: m.Add(pi[0, i, k] + pi[0, k, i] + pi[1, i, k] + pi[1, k, i] + pi[2, i, k] + v >= g[i][j] + g[k][j] - 1)
    for j in JJ:  # momentos multiplicados por 2
        for d in range(3):
            mu = []
            for i in I:
                v = m.NewIntVar(-2 * M, 4 * M, ''); mu.append(v); e = 2 * pos[i][d] + l[i][d] - (D[j][d] if d < 2 else 0)
                m.Add(v - e <= 4 * M * (1 - g[i][j])); m.Add(v - e >= -4 * M * (1 - g[i][j]))
                m.Add(v <= 4 * M * g[i][j]); m.Add(v >= -4 * M * g[i][j])
            T = sum(q[i] * mu[i] for i in I); W = sum(q[i] * g[i][j] for i in I)
            lim = int(0.05 * D[j][d]) if d < 2 else int(2 * DZ[J[j]])
            m.Add(T <= lim * W)
            if d < 2: m.Add(T >= -lim * W)
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = workers
    st = s.Solve(m)
    sol = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = [(next(j for j in JJ if s.Value(g[i][j])), i) + tuple(s.Value(pos[i][d]) for d in range(3)) + next(O[i][k] for k in range(len(O[i])) if s.Value(r[i][k])) for i in I]
    return s.StatusName(st), sol


def check(job):
    path, (c, v), tl, workers = job
    it = o.read(path); st, sol = model(it, c, tl, workers); val = '-'
    if sol:
        with tempfile.NamedTemporaryFile('w', suffix='.sol', delete=False) as f:
            f.write('uld;type;substructure;item;x;y;z;l;w;h\n' + ''.join(';'.join(map(str, (r[0], c[r[0]], 0) + r[1:])) + '\n' for r in sorted(sol)))
        p = subprocess.run([sys.executable, os.path.join(HERE, 'validate_uld.py'), path, ULDS, f.name, '--cog_rel', '0.05'], capture_output=True, text=True)
        val = ' '.join(p.stdout.strip().split('\n')[-1].split()) or p.stderr.strip(); os.remove(f.name)
    C = o.combos(U, sum(b[0] * b[1] * b[2] for b in it) * 1e-9, sum(b[3] for b in it), v - 0.01)[-3:]
    cheaper = [('+'.join(map(str, x)), model(it, list(x), tl, workers)[0]) for _, x in C]
    return os.path.basename(path)[:-4], '+'.join(map(str, c)), st, cheaper, val


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--time', type=float, default=100); ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('optima'); ap.add_argument('instances', nargs='+')
    a = ap.parse_args(); opt = read_optima(a.optima)
    jobs = [(p, opt[k], a.time, a.workers) for p in a.instances for k in [os.path.basename(p)[:-4]] if k in opt]
    with Pool(a.jobs) as pool:
        for k, c, st, cheaper, val in pool.imap(check, jobs):
            print(k, 'optima', c, st, '| mas baratas', ' '.join(f'{x}:{s}' for x, s in cheaper) or '-', '| validador:', val, flush=True)
