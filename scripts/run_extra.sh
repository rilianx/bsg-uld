#!/bin/bash
# Experimentos del paper que no estan en run_all.sh. Requiere el binario compilado (build/BSG_ULD).
#   loaders        BSG contra los cargadores aleatorizados, con y sin reduccion (Tabla 7): run_loaders.sh
#   heterogeneity  instancias sinteticas de make_synthetic.py (Tabla 8)
#   no_cogz        sin la altura maxima del CoG
#   optimal        optimos y cotas con CP-SAT (Tabla 9; requiere ortools y los resultados de loaders)
# uso: scripts/run_extra.sh <experimento> <salida> [JOBS]
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd); X=$1; mkdir -p "$2"; OUT=$(cd "$2" && pwd)
N=$(nproc); export JOBS=${3:-$(( N>2 ? N-2 : 1 ))} BIN=${BIN:-$ROOT/build/BSG_ULD}
cd "$ROOT"
case $X in
loaders)
	INSTANCES=Final_instances REPS="1 2 3 4 5" TIMES="0.1 1" scripts/run_loaders.sh "$OUT" $JOBS;;
heterogeneity)
	[ -d instances/synthetic ] || python3 scripts/make_synthetic.py
	export INSTANCES=synthetic
	for t in 0.1 1; do for r in 1 2; do for c in paquay adapted; do
		for a in "b500" "b1 --max_bl 1" "b2000 --max_bl 2000" "grasp --loader grasp --grasp_d 0.8"; do
			set -- $a; n=$1; shift
			scripts/run_uld.sh $c $OUT/$c.$n.t$t.r$r -t $t "$@" --seed $r
		done; done; done; done;;
no_cogz)
	awk -F';' 'BEGIN{OFS=";"}{$8=1000000; print}' instances/uld.csv > $OUT/uld_nocogz.csv
	for c in paquay adapted one; do for t in 0.1 1; do
		scripts/run_uld.sh $c $OUT/$c.t$t -t $t --uld $OUT/uld_nocogz.csv; done; done;;
optimal)
	S=${SOLS:-results/loaders}; I=instances/Final_instances; O="python3 scripts/optimal_uld.py --out $OUT/solutions --sols"
	$O $S/paquay.*.red.t1.r* -- $I/n10sample*.csv > $OUT/optimal_10.txt
	$O $S/paquay.*.red.t1.r* -- $I/n20sample*.csv > $OUT/optimal_20_pass1.txt
	python3 scripts/optimal_uld.py --time 1800 --workers 8 --jobs 4 --resume $OUT/optimal_20_pass1.txt --out $OUT/solutions \
		--sols $S/paquay.*.red.t1.r* -- $I/n20sample*.csv > $OUT/optimal_20_pass2.txt;;
*) echo "experimento desconocido: $X"; exit 1;;
esac
