# BSG-ULD: beam search for air cargo palletization

Code, instances, solutions and scripts of the paper

> I. Araya. *A beam search for the air cargo palletization problem with weight distribution
> constraints.* Submitted to Computers & Operations Research.

`BSG_ULD` loads a set of heterogeneous boxes into unit load devices (ULDs) of minimum total
volume. The ULDs have beveled corners, a weight capacity, a floor edge for the cargo net locks
and an optional substructure; the boxes have allowed orientations and may be fragile; every box
must be supported; and the center of gravity (CoG) of each ULD must lie in a given area around
its geometric center. This is the problem of Paquay et al. (2016, 2018) with the extensions of
Heßler et al. (2025).

Each ULD is loaded by BSG, a beam search guided by a greedy algorithm that places blocks of
boxes in maximal free spaces and evaluates them with the VCS function (Araya & Riff, 2014;
Araya et al., 2017). The ULDs are loaded one at a time, and the total volume is then reduced by
removing a ULD, inserting its boxes into the others and loading the rest into at most two
smaller ULDs.

## Build

Requirements: a C++11 compiler and CMake. The scripts need Python 3 (the comparison with
Heßler et al. also needs scipy).

    git clone https://github.com/rilianx/bsg-uld.git
    cd bsg-uld
    mkdir build && cd build
    cmake .. -DCMAKE_BUILD_TYPE=Release
    make

## Usage

    ./build/BSG_ULD <instance.csv> [options]

The ULD types are read from `uld.csv` in the parent directory of the instance (or `--uld`).
The three settings of the paper:

    # Paquay: original instances, CoG deviation 5% of the half dimensions
    ./build/BSG_ULD instances/Final_instances/n50sample0.csv -t 0.1 --cog_rel 0.05 -v

    # Adapted: floor edge and substructure, support by area with padding, CoG deviation 10%
    ./build/BSG_ULD instances/Final_instances/n50sample0.csv -t 0.1 \
        --edge 10 --edge_offset 10 --min_overlap 0.9 --padding 10 --cog_rel 0.1 -v

    # One: adapted with one ULD of each type (some boxes may remain unloaded)
    ./build/BSG_ULD instances/Final_instances/n50sample0.csv -t 0.1 \
        --edge 10 --edge_offset 10 --min_overlap 0.9 --padding 10 --cog_rel 0.1 --uld_count 1 -v

`-t` is the time limit of each run of BSG in the construction (seconds, without the block
generation); the improvement phases use `0.1 t`. A ULD is loaded several times, so the total
time per instance is several times `t`: with `-t 0.1` it is about 0.5–1 s, comparable to the
algorithm of Heßler et al. on their machine.

Main options (`./build/BSG_ULD --help` lists all of them):

| option | meaning | default |
|---|---|---|
| `-t` | time limit of each run of BSG (s) | 1 |
| `--cog_rel` | maximum CoG deviation in x and y, relative to the half dimensions | ULD file |
| `--edge`, `--edge_offset` | width and height of the floor edge (mm); with an edge, a substructure is also tried | 0 |
| `--min_overlap`, `--padding` | support by area: minimum supported proportion and maximum height of the padding material | 0 (four corners only) |
| `--uld_count` | number of ULDs of each type | unlimited |
| `--cog_penalty` | penalty λ of the CoG excess in the value of a loading | 1.4035 |
| `--theta` | weight θ of the ULD volume in the choice of the ULD type (negative: rule of Heßler et al.) | 0.2316 |
| `--alpha`, `--beta`, `--gamma`, `-p` | parameters of the VCS function | 0.5139, 4.7497, 0.7727, 0.088 |
| `--max_bl` | maximum number of blocks | 500 |
| `--must_w` | limited ULDs: extra weight of the boxes that must be loaded in the ULD | 10 |
| `--restarts` | limited ULDs: maximum number of restarts of the construction | 3 |
| `-o file` | write the solution | |
| `-v` | print the loaded ULDs | |

`--loader grasp|rvcs` replaces BSG by a randomized constructive loader (`--grasp_d`, `--grasp_fixed`, `--seed`).
The options `--no_face_anchor`, `--no_translate`, `--corner_anchor`, `--no_substructure`, `--no_ruin`,
`--reduce_new 1`, `--eliminate_only`, `--no_eliminate`, `--cog_greedy`, `--scratch` and
`--priority` switch components off or on for the ablation study.

## Solutions and validation

With `-o file` the solution is written with one line per box: ULD, ULD type, substructure,
item (line of the instance file, from 0), position and dimensions. It can be checked with an
independent validator, which shares no code with the solver:

    python3 scripts/validate_uld.py <instance.csv> instances/uld.csv <solution> [options]

with the same problem options as the solver (`--cog_rel`, `--edge`, `--edge_offset`,
`--min_overlap`, `--padding`) and `--allow_unloaded` when the number of ULDs is limited.

It checks that every box is inside its ULD and its cuts, outside the edge, not overlapping other
boxes, supported, not on a fragile box and within the weight capacity, and it counts the ULDs
whose CoG is out of range. All the solutions of the paper pass it.

## Reproducing the experiments

| paper | command | results |
|---|---|---|
| Tables 3, 5 and 6, Figure 6, supplementary material | `scripts/run_all.sh results/main` | `results/main` |
| Table 7 (BSG and randomized loaders) | `scripts/run_extra.sh loaders results/loaders` | `results/loaders` |
| Table 8 (heterogeneity of the cargo) | `scripts/run_extra.sh heterogeneity results/heterogeneity` | `results/heterogeneity` |
| Section 5.2 (without the vertical CoG limit) | `scripts/run_extra.sh no_cogz results/no_cogz` | `results/no_cogz` |
| Table 9 (optima and lower bounds) | `scripts/run_extra.sh optimal results/optimal` | `results/optimal` |

The runs compile the code when needed, use one thread per run, validate every solution, and write the
commit and the machine in `environment.txt`. The time limits are CPU times, so the results depend on the
processor; the runs of the paper used two Intel Xeon E5-2620 v4 with 14 runs in parallel. The optima
do not depend on the processor; `optimal_uld.py` requires `ortools` (we used 9.15).

The MIP formulation of the appendix is checked against the optima with 10 boxes (it accepts the optimal
combination of ULDs and rejects the next cheaper ones; also requires `ortools`):

    python3 scripts/check_mip.py results/optimal/log_10.txt instances/Final_instances/n10sample*.csv

With optima computed by `run_extra.sh`, the first file is `optimal_10.txt`.

`scripts/tables.py` prints the numbers of Tables 3, 5, 7, 8 and 9 from the results (it only needs the
Python standard library), `scripts/paper_stats.py` the detailed comparison with Heßler et al. (requires
scipy), `scripts/summarize.py` a summary of any run (Table 6) and `scripts/collect.py` the data of the time figure.

The synthetic instances (`instances/synthetic`) are generated by `scripts/make_synthetic.py` with a fixed
seed. The parameters were tuned with irace on the 150 training instances (`tuning/`).

## Results of the paper

The complete results (solver output, solution and validation of every run) are archived in Zenodo together with
this code (the DOI will be added here when the deposit is published). The same archive is attached to the release
[`cor-revision`](https://github.com/rilianx/bsg-uld/releases/tag/cor-revision). In that archive, after extracting the files of `results/`,

    for f in results/*.tar.xz; do tar xf $f -C results; done
    python3 scripts/tables.py

prints the tables. `results/tables.txt` contains its output. Each run is a directory with three files per
instance: `.out` (output of the solver), `.sol` (solution) and `.val` (output of the validator).
The names of the runs in `main` are `final_<setting>_t<t>_r<run>`, `abl_<setting>_<component>`,
`lambda<value>_<setting>`, `maxbl<blocks>_<setting>`, `curve_<setting>_t<t>` and `curvefull_<setting>_t<t>`;
those in `loaders` are `<setting>.<loader>.<red|nored>.t<t>.r<run>`, where `grasp` is the loader R-box of the paper and
`rvcs` is R-block, with (`red`) or without (`nored`) the reduction phase.

The version of the original submission is tagged `cor-submission`.

## Contents

* `src/`: the search framework (`State`, `SearchStrategy`, `Greedy`, `BSG`, `DoubleEffort`), the
  problem (`clpState`, `Block`, `Container`, `ULD`, `VCS_Function`) and the driver
  `main_uld.cpp`.
* `instances/`: the instances of Paquay et al. (2018): 300 final instances
  (`Final_instances`), 150 preliminary instances used for tuning (`training`) and the six ULD
  types of a Boeing 777 (`uld.csv`); and 150 synthetic instances with 5 to 100 box types (`synthetic`).
* `hessler/`: results of Heßler et al. (2025) per instance and per ULD (Tables 8–13 of their
  online appendix).
* `scripts/`:
  * experiments: `run_all.sh` and `run_extra.sh` (see above), based on `run_uld.sh` (one configuration) and
    `run_loaders.sh`; `optimal_uld.py` (optima and lower bounds with CP-SAT); `check_mip.py`
    (check of the MIP formulation); `make_synthetic.py`;
  * validation: `validate_uld.py`;
  * analysis: `tables.py`, `paper_stats.py`, `summarize.py`, `summarize_loaders.py`, `compare_hessler.py` and `collect.py`;
  * others: `parse_hessler_ulds.py` (extracts the tables of Heßler et al.) and `lower_bound_uld.py` (a simple bound
    on the number of ULDs, not used in the paper).
* `tuning/`: irace scenario.
* `results/`: tables of the paper (`tables.txt`) and machine of the experiments (`environment.txt`). The complete
  runs are in the Zenodo archive.

## References

* I. Araya, M.-C. Riff (2014). A beam search approach to the container loading problem.
  *Computers & Operations Research* 43, 100–107.
* I. Araya, K. Guerrero, E. Nuñez (2017). VCS: A new heuristic function for selecting boxes in
  the single container loading problem. *Computers & Operations Research* 82, 27–35.
* C. Paquay, M. Schyns, S. Limbourg (2016). A mixed integer programming formulation for the
  three-dimensional bin packing problem deriving from an air cargo application. *International
  Transactions in Operational Research* 23(1–2), 187–213.
* C. Paquay, S. Limbourg, M. Schyns (2018). A tailored two-phase constructive heuristic for the
  three-dimensional Multiple Bin Size Bin Packing Problem with transportation constraints.
  *European Journal of Operational Research* 267(1), 52–64.
* K. Heßler, T. Hintsch, L. Wienkamp (2025). A fast optimization approach for a complex
  real-life 3D Multiple Bin Size Bin Packing Problem. *European Journal of Operational Research*
  327(3), 820–837.

If you use this code, please cite the paper above. The instances are those of Paquay et al.
(2018); please also cite their work.

## License

GPL-3.0 (see `LICENSE`).
