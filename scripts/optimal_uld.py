#!/usr/bin/env python3
"""
Optimos o cotas inferiores del volumen de los ULDs para instancias pequenas (setting paquay).

Para cada instancia toma la mejor solucion conocida (la de menor volumen, con el CoG en rango, en
los directorios dados) y recorre, de menor a mayor volumen, las combinaciones de ULDs mas baratas.
Con CP-SAT prueba si las cajas caben en cada una, en tres etapas:
  relajada: una orientacion permitida por caja, sin intersecciones, dentro del ULD y de sus
            recortes, y peso maximo; si es infactible, tambien lo es el problema completo
  completa: ademas soporte de las cuatro esquinas, nada sobre cajas fragiles y CoG (x, y)
  exacta:   la completa sin las holguras del truncamiento (posiciones enteras, en mm) y con la
            altura maxima del CoG
Si ninguna cabe, la mejor solucion conocida es optima. Si una cabe en la etapa exacta, es una
solucion mejor (y la mas barata, si las anteriores son infactibles) y se escribe para el validador.
Si alguna queda sin decidir, su volumen es la cota inferior.

Con --resume se leen los resultados de una corrida anterior y solo se intentan, directamente con la
etapa completa, las combinaciones sin decidir, de mayor a menor volumen: si las cajas no caben en
una, tampoco caben en las que ella contiene (contains), que se descartan sin probarlas.

Las posiciones son enteras (mm) sin perdida de generalidad: las dimensiones son enteras, y al
truncar las posiciones de una solucion se conservan las separaciones, los apoyos y los limites;
los recortes y el CoG se relajan en lo que puede cambiar al truncar.

uso: optimal_uld.py [--time T] [--workers W] [--jobs J] [--out DIR] [--resume ARCHIVO] --sols DIR [DIR ...] -- <instancia.csv> ...
Requiere ortools. Los limites son de tiempo de reloj por combinacion y etapa.
"""
import argparse, glob, os, re, sys, time
from itertools import permutations
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
COG = 0.05


def read(path):
    return [[float(x) for x in l.strip().split(';') if x] for l in open(path) if l.strip()]


def read_ulds():
    U = {}
    for f in read(os.path.join(HERE, '..', 'instances', 'uld.csv')):
        L, W, H = map(int, f[:3])
        cuts = []
        for k in range(4):
            a, b, c = map(int, f[8 + 3 * k:11 + 3 * k])
            if (a, b, c) != (0, 0, 0):
                s = 1 if a * H / 2 + b * L / 2 <= c else -1
                cuts.append((s * a, s * b, s * c))  # a z + b x <= c
        U[int(f[21])] = dict(D=(L, W, H), cap=f[3], cuts=cuts, vol=f[20] * 1e-9, dz=int(f[7]))
    return U


def orientations(it):
    return sorted({(int(it[p[0]]), int(it[p[1]]), int(it[p[2]])) for p in permutations(range(3)) if it[4 + p[2]] == 1})


def solve(U, items, combo, full, tl, workers, exact=False):
    """estado de CP-SAT y, si es factible, la solucion [(uld, caja, x, y, z, l, w, h)]"""
    from ortools.sat.python import cp_model
    m = cp_model.CpModel()
    n, B = len(items), range(len(combo))
    wt = [int(round(i[3] * 10)) for i in items]
    big = [max(U[t]['D'][d] for t in combo) for d in range(3)]
    pos = [[m.NewIntVar(0, big[d], '') for d in range(3)] for _ in range(n)]
    ors, o, dim, inb, oj = [], [], [], [], {}
    for a in range(n):
        R = orientations(items[a]); ors.append(R)
        o.append([m.NewBoolVar('') for _ in R]); m.AddExactlyOne(o[a])
        dim.append([sum(r[d] * v for r, v in zip(R, o[a])) for d in range(3)])
        inb.append([m.NewBoolVar('') for _ in B]); m.AddExactlyOne(inb[a])
        for j in B:
            D = U[combo[j]]['D']
            for k, r in enumerate(R):
                v = m.NewBoolVar(''); oj[a, j, k] = v
                m.AddImplication(v, inb[a][j]); m.AddImplication(v, o[a][k])
                m.AddBoolOr([v, inb[a][j].Not(), o[a][k].Not()])
                if any(r[d] > D[d] for d in range(3)): m.Add(v == 0); continue
                for d in range(3): m.Add(pos[a][d] + r[d] <= D[d]).OnlyEnforceIf(v)
                for (ca, cb, cc) in U[combo[j]]['cuts']:
                    m.Add(ca * (pos[a][2] + (r[2] if ca > 0 else 0)) + cb * (pos[a][0] + (r[0] if cb > 0 else 0))
                          <= cc + (0 if exact else abs(ca) + abs(cb))).OnlyEnforceIf(v)
    for j in B:
        u = U[combo[j]]; D = u['D']
        m.Add(sum(wt[a] * inb[a][j] for a in range(n)) <= int(round(u['cap'] * 10)))
        m.Add(sum(int(items[a][0] * items[a][1] * items[a][2]) // 1000 * inb[a][j] for a in range(n)) <= int(u['vol'] * 1e6) + 1)
        for d in range(3):  # redundante: area ocupada en cada plano perpendicular al eje d
            iv, dem = [], []
            for a in range(n):
                for k, r in enumerate(ors[a]):
                    if any(r[e] > D[e] for e in range(3)): continue
                    iv.append(m.NewOptionalFixedSizeIntervalVar(pos[a][d], r[d], oj[a, j, k], ''))
                    dem.append(r[(d + 1) % 3] * r[(d + 2) % 3])
            m.AddCumulative(iv, dem, D[(d + 1) % 3] * D[(d + 2) % 3])
        # simetria: ULDs iguales ordenados por peso
        if j and combo[j] == combo[j - 1]:
            m.Add(sum(wt[a] * inb[a][j] for a in range(n)) <= sum(wt[a] * inb[a][j - 1] for a in range(n)))
    # simetria: reflejar un ULD en y (y en x, si sus recortes son simetricos) da otra carga valida: la
    # caja mas grande queda en la primera mitad de su ULD
    g = max(range(n), key=lambda a: items[a][0] * items[a][1] * items[a][2])
    for j in B:
        D = U[combo[j]]['D']
        m.Add(2 * pos[g][1] + dim[g][1] <= D[1]).OnlyEnforceIf(inb[g][j])
        if combo[j] in (3, 5, 6): m.Add(2 * pos[g][0] + dim[g][0] <= D[0]).OnlyEnforceIf(inb[g][j])
    sep = {}
    same = {}
    for a in range(n):
        for b in range(a + 1, n):
            for (p, q) in ((a, b), (b, a)):
                for d in range(3):
                    v = m.NewBoolVar(''); sep[p, q, d] = v
                    m.Add(pos[p][d] + dim[p][d] <= pos[q][d]).OnlyEnforceIf(v)
            s = m.NewBoolVar(''); same[a, b] = same[b, a] = s
            for j in B: m.AddBoolOr([inb[a][j].Not(), inb[b][j].Not(), s])
            for j in B: m.AddBoolOr([s.Not(), inb[b][j].Not(), inb[a][j]])
            m.AddBoolOr([sep[p, q, d] for (p, q) in ((a, b), (b, a)) for d in range(3)] + [s.Not()])
    if full:
        for a in range(n):
            floor = m.NewBoolVar(''); m.Add(pos[a][2] == 0).OnlyEnforceIf(floor)
            for b in range(n):
                if b == a or items[b][7] != 1: continue
                # b fragil: a no la toca por arriba (separadas en x o y, o a no parte en su cara superior)
                ab = m.NewBoolVar('')
                m.Add(pos[a][2] >= pos[b][2] + dim[b][2] + 1).OnlyEnforceIf(ab)
                m.AddBoolOr([same[a, b].Not(), ab, sep[a, b, 2]] + [sep[p, q, d] for (p, q) in ((a, b), (b, a)) for d in (0, 1)])
            for cx in (0, 1):
                for cy in (0, 1):
                    S = [floor]
                    for b in range(n):
                        if b == a or items[b][7] == 1: continue
                        v = m.NewBoolVar(''); S.append(v)
                        m.AddImplication(v, same[a, b])
                        m.Add(pos[a][2] == pos[b][2] + dim[b][2]).OnlyEnforceIf(v)
                        for d, c in ((0, cx), (1, cy)):
                            p = pos[a][d] + (dim[a][d] if c else 0)
                            m.Add(p >= pos[b][d]).OnlyEnforceIf(v)
                            m.Add(p <= pos[b][d] + dim[b][d]).OnlyEnforceIf(v)
                    m.AddBoolOr(S)
        for j in B:
            D = U[combo[j]]['D']
            for d in (0, 1):  # |2 cog - D| <= COG D (con 2 mm de holgura por el truncamiento)
                T = []
                for a in range(n):
                    c = m.NewIntVar(-D[d], big[d] * 2, '')
                    m.Add(c == 2 * pos[a][d] + dim[a][d] - D[d]).OnlyEnforceIf(inb[a][j])
                    m.Add(c == 0).OnlyEnforceIf(inb[a][j].Not())
                    T.append(wt[a] * c)
                lim = int(COG * D[d]) + (0 if exact else 2)
                W = sum(wt[a] * inb[a][j] for a in range(n))
                m.Add(sum(T) <= lim * W); m.Add(sum(T) >= -lim * W)
            if exact:  # altura maxima del CoG
                T = []
                for a in range(n):
                    c = m.NewIntVar(0, 2 * big[2], '')
                    m.Add(c == 2 * pos[a][2] + dim[a][2]).OnlyEnforceIf(inb[a][j])
                    m.Add(c == 0).OnlyEnforceIf(inb[a][j].Not())
                    T.append(wt[a] * c)
                m.Add(sum(T) <= 2 * U[combo[j]]['dz'] * sum(wt[a] * inb[a][j] for a in range(n)))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = workers
    st = s.Solve(m)
    if st == cp_model.INFEASIBLE: return 'INF', None
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return '?', None
    out = []
    for a in range(n):
        j = next(j for j in B if s.Value(inb[a][j])); r = next(r for r, v in zip(ors[a], o[a]) if s.Value(v))
        out.append((j, a) + tuple(s.Value(pos[a][d]) for d in range(3)) + r)
    return 'FAC', out


def contains(C, D, weight):
    """toda carga de la combinacion C se puede pasar a D: cada ULD de C a un ULD distinto de D que lo
    contiene, con la carga centrada (y girada 90 grados si hace falta), limites del CoG mas amplios
    y mas capacidad. El 3 cabe en el 2, pero con 46 kg menos de capacidad: solo si no importa"""
    up = {1: {1, 3, 2, 4, 6, 5}, 3: {3, 4, 6, 5}, 2: {2, 5}, 4: {4, 6}, 6: {6}, 5: {5}}
    if weight <= 2945: up[3] = up[3] | {2}
    def rec(C, D):
        return not C or any(d in up[C[0]] and rec(C[1:], D[:i] + D[i + 1:]) for i, d in enumerate(D))
    return len(C) <= len(D) and rec(tuple(C), tuple(D))


def combos(U, vmin, wmin, vmax):
    T = sorted(U, key=lambda t: U[t]['vol']); res = []
    def rec(i, c, v):
        if v >= vmin - 1e-9 and sum(U[t]['cap'] for t in c) >= wmin: res.append((v, tuple(c)))
        for k in range(i, len(T)):
            if v + U[T[k]]['vol'] < vmax - 1e-6: rec(k, c + [T[k]], v + U[T[k]]['vol'])
    rec(0, [], 0.0)
    return sorted(res)


def best_known(U, dirs, k):
    best = None
    for d in dirs:
        v = open(f'{d}/{k}.val').read()
        if 'feasible 1' not in v or 'cog_violations 0' not in v: continue
        c = sorted(int(t) for t in re.findall(r'^ULD \d+ type (\d+)', open(f'{d}/{k}.out').read(), re.M))
        x = sum(U[t]['vol'] for t in c)
        if best is None or x < best[0] - 1e-9: best = (x, c)
    return best


def write(A, k, c, sol):
    if not A.out: return
    with open(f'{A.out}/{k}.sol', 'w') as g:
        g.write('uld;type;substructure;item;x;y;z;l;w;h\n')
        for r in sorted(sol): g.write(';'.join(map(str, (r[0], c[r[0]], 0) + r[1:])) + '\n')


def run(job):
    f, A = job
    U = read_ulds(); items = read(f); k = os.path.basename(f)[:-4]; t0 = time.time()
    ub, uc = best_known(U, A.sols, k); known = ub
    C = combos(U, sum(i[0] * i[1] * i[2] for i in items) * 1e-9, sum(i[3] for i in items), ub)
    lb, entera, log = None, False, []
    if A.resume:
        W = sum(i[3] for i in items); prev = {}
        for l in open(A.resume):
            if l.split()[0] == k:
                for x in l.split('|')[1].split(): c, _, r = x.split(':'); prev[tuple(map(int, c.split('+')))] = r
        vol = lambda c: sum(U[t]['vol'] for t in c)
        fac = [c for c in prev if prev[c] == 'FAC']
        if fac: uc = list(min(fac, key=vol)); ub = min(ub, vol(uc))
        inf = [c for c in prev if prev[c] == 'INF']
        todo = sorted((c for c in prev if prev[c] == '?'), key=vol, reverse=True); und = []
        for c in todo:
            if vol(c) >= ub - 1e-9: continue
            if any(contains(c, d, W) for d in inf): log.append(f"{'+'.join(map(str, c))}:dom:INF"); continue
            st, sol = solve(U, items, c, True, A.time, A.workers); et = 'comp'
            if st == 'FAC': st, sol = solve(U, items, c, True, A.time, A.workers, True); et = 'exac'
            log.append(f"{'+'.join(map(str, c))}:{et}:{st}")
            if st == 'INF': inf.append(c); entera = entera or et == 'exac'
            elif st == 'FAC': ub, uc = vol(c), list(c); write(A, k, c, sol)
            else: und.append(c)
        und = [c for c in und if vol(c) < ub - 1e-9 and not any(contains(c, d, W) for d in inf)]
        if und: lb = min(map(vol, und))
        C = []
    for v, c in C:
        st, sol = solve(U, items, c, False, A.time, A.workers); et = 'rel'
        if st != 'INF': st, sol = solve(U, items, c, True, A.time, A.workers); et = 'comp'
        if st == 'FAC':
            st, sol = solve(U, items, c, True, A.time, A.workers, True); et = 'exac'
            if st == 'INF': entera = True
        log.append(f"{'+'.join(map(str, c))}:{et}:{st}")
        if st == 'FAC':
            ub, uc = v, list(c)
            write(A, k, c, sol)
            break
        if st == '?' and lb is None: lb = v
    if lb is None: lb = ub
    return (f"{k} conocida {known:.3f} mejor {ub:.3f} {'+'.join(map(str, uc))} cota {lb:.3f} "
            f"{'abierta' if lb < ub - 1e-9 else 'OPTIMA_ENTERA' if entera else 'OPTIMA'} combinaciones {len(C)} tiempo {time.time() - t0:.1f} | {' '.join(log)}")


if __name__ == '__main__':
    P = argparse.ArgumentParser()
    P.add_argument('--time', type=float, default=60); P.add_argument('--workers', type=int, default=4)
    P.add_argument('--jobs', type=int, default=3); P.add_argument('--out'); P.add_argument('--resume')
    P.add_argument('--sols', nargs='+', required=True); P.add_argument('inst', nargs='+')
    A = P.parse_args()
    if A.out: os.makedirs(A.out, exist_ok=True)
    with Pool(A.jobs) as p:
        for l in p.imap(run, [(f, A) for f in A.inst]): print(l, flush=True)
