#!/usr/bin/env python3
"""
Instancias sinteticas para medir el efecto de la heterogeneidad de la carga (cantidad de cajas y
volumen total fijos, cantidad de tipos de caja variable).

Las cajas se sacan de las cajas distintas de las instancias de Paquay et al. (2018) en
instances/training y Final_instances. Cada instancia tiene N cajas de k tipos distintos elegidos
al azar (N/k cajas de cada uno); se repite el sorteo hasta que el volumen total queda a lo mas a
5% de VOL.

uso: make_synthetic.py   (escribe instances/synthetic/k<k>sample<i>.csv; semilla fija)
"""
import glob, os, random

N, VOL, TYPES, SAMPLES, TOL = 100, 57.0, (5, 10, 20, 50, 100), 30, 0.05
root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'instances')
pool = sorted({l.strip() for d in ('training', 'Final_instances')
               for f in glob.glob(os.path.join(root, d, '*.csv')) for l in open(f) if l.strip()})


def vol(b):
    l, w, h = map(float, b.split(';')[:3])
    return l * w * h * 1e-9


os.makedirs(os.path.join(root, 'synthetic'), exist_ok=True)
rng = random.Random(2026)
for k in TYPES:
    for i in range(SAMPLES):
        while True:
            T = rng.sample(pool, k)
            if abs(sum(map(vol, T)) * N / k - VOL) <= TOL * VOL: break
        B = T * (N // k)
        rng.shuffle(B)
        with open(os.path.join(root, 'synthetic', f'k{k}sample{i}.csv'), 'w') as f:
            f.write('\n'.join(B) + '\n')
