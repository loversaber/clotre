# clotre

Builds a cell differentiation tree from a clonal (lineage tracing) single-cell dataset, such as LARRY barcoding, by
combining three methods:

- **CARTA**: progenitor types and their tree, from which fates the clones share (clonal);
- **PAGA**: which cell populations are connected in gene expression (no barcodes);
- **CoSpar**: how strongly fates share clones (clonal fate coupling).

From the three methods clotre makes candidate edges between populations, each with its evidence, a consensus fate
tree, and a transition graph. The graph can be used for clonal kinetics with
[clokin](https://github.com/loversaber/clokin) (CLADES).

## Install

`envs/` has the three environments clotre was run with (Linux x86-64): `<name>.conda.txt` lists the conda packages
and `<name>.pip.txt` the pip packages, all with fixed versions. To install them, and CARTA at the version used:

```bash
for e in main carta cospar; do
  conda create -y -n clotre_$e --file envs/$e.conda.txt
  conda run -n clotre_$e pip install --no-deps -r envs/$e.pip.txt
done
git clone https://github.com/raphael-group/CARTA && git -C CARTA checkout cd5733c9
```

| environment | used for | main packages |
|---|---|---|
| `clotre_main` | `run.py` and steps 1, 3, 4, 6-8 | python 3.11, scanpy 1.11 |
| `clotre_carta` | CARTA (steps 2, 9) | python 3.10, gurobipy 11.0 (needs a [Gurobi licence](https://www.gurobi.com/academia/), free for academics) |
| `clotre_cospar` | CoSpar (steps 5, 10) | python 3.9, cospar 0.5.0 |

Then set in your config the python of each environment (`tools.python`, `tools.carta_python`,
`support.cospar_python`), the CARTA folder (`tools.carta_dir`) and the Gurobi licence (`tools.gurobi_license`).
Jobs run with SLURM (`tools.slurm_cpu_account`, `tools.slurm_cpu_partition`); `--here` runs the tree in the current
shell instead.

## Run

```bash
conda activate clotre_main
python run.py tree <config>      # steps 1-8 (SLURM CPU job; --here: in this shell)
python run.py status <config>
python run.py export <config>    # main results -> results/tree/ next to the config
python run.py check <config>     # optional: CARTA with other input filters (step 9)
python run.py groups <config>    # optional: CoSpar per group of cells, e.g. tissue (step 10)
```

All paths in a config are relative to the config's folder. Outputs go to `work/` there. A config can start with
`base: <other config>` and change only some settings, e.g. a private copy with your `tools` paths.

## Example: CLADES cord blood data

`examples/cord_blood/` runs clotre on the human cord blood LARRY data published with CLADES (days 3, 10 and 17;
24,885 cells, 3,246 clones):

> Gao M, Barile M, Chabra S, Haltalli M, Calderbank EF, Chao Y, Zheng W, Wilson NK, Laurenti E, Göttgens B, Huang Y.
> CLADES: a hybrid NeuralODE-Gillespie approach for unveiling clonal cell fate and differentiation dynamics.
> Nat Commun 16 (2025). https://doi.org/10.1038/s41467-025-63150-6

The files in `inputs/` are made by `prepare_input.py` from the processed data on figshare
(https://doi.org/10.6084/m9.figshare.27908142, `CordBlood_Refine`, CC BY 4.0) and the CLADES graph
(github.com/StatBiomed/clonaltrans, release v1.2.0, MIT licence). Copy `config.yaml`, set the `tools` paths, then:

```bash
cd examples/cord_blood
python ../../run.py tree config.yaml --here   # a few minutes
python ../../run.py export config.yaml
```

`results/tree/` has the outputs of this run (see below).

## Your data

Two input files and a config (start from `examples/cord_blood/config.yaml`):

| input | content |
|---|---|
| `inputs.cells` (parquet) | one row per cell: clone (`columns.clone`; empty, `nan` or `None` = no barcode), cell type (`columns.celltype`), timepoint (`columns.timepoint`), and the UMAP (`columns.umap`, for the PAGA figure) |
| `support.pca` (parquet) | a PCA (or Harmony) of the same cells in the same order, for PAGA and CoSpar |

Settings to choose:

| config | meaning |
|---|---|
| `cell_filter` | cells to keep (column: value) |
| `timepoints` | timepoint names in the cell table and their days |
| `populations` | populations (cell types merged into each); the first one is the root |
| `terminal` | populations at the end of differentiation |
| `carta.fates` | cell type -> fate (`Undifferentiated` = not a fate, e.g. progenitors) |
| `carta.threshold` | fate profiles seen in fewer clones are left out of CARTA (1 = CARTA's default: none) |
| `carta.kmax`, `carta.k` | sweep k = 1..kmax progenitors; k of the tree (`elbow` = kneedle choice) |
| `support.cospar_times` | CoSpar on all timepoints pooled (`all`, used for the tree) and on single timepoints |
| `edges.*` | candidate edges and evidence thresholds (see `steps/06_edges.py` and `steps/08_consensus.py`) |
| `edges.previous_graph` | optional: a graph table whose edges are also candidates, e.g. from an earlier analysis |
| `colors`, `abbr`, `hierarchy_order` | optional: population colours, short names and left-to-right order in the plots |

## Steps

| step | what it does | writes (`work/`) |
|---|---|---|
| 1 | clone x fate matrix (a clone has a fate if it has at least `carta.min_cells_per_fate` cells of it) | `carta/clone_type_mat.csv`, `profiles.csv` |
| 2 | CARTA integer program (tree mode) for k = 1..kmax | `carta/sweep/` |
| 3 | discrepancy against k, elbow, tree at the chosen k | `carta/pareto.pdf`, `tree_k<k>.pdf`, `tree_k<k>_progenitors.csv` |
| 4 | PAGA connectivity between populations (kNN graph on the PCA) | `support/paga_connectivity.csv`, `paga_umap.pdf` |
| 5 | CoSpar fate coupling (source `X_clone`), between fates and between populations, pooled and per timepoint | `support/cospar_coupling_*.csv` |
| 6 | candidate edges (PAGA links and the edges of `edges.previous_graph`), each with its evidence: share of A's first-timepoint clones with cells in B later, PAGA connectivity, and a status (agree, clonal only, PAGA only, ...) | `support/edges.csv`, `potency.csv` |
| 7 | fate similarity of each method and its average-linkage tree | `support/trees.pdf`, `fate_similarity_*.csv` |
| 8 | consensus fate tree (mean of the methods' ranked similarities) and transition graph | `support/consensus_tree.pdf`, `transition_graph.csv`, `transition_tree.pdf`, `transition_edges.csv` |
| 9 | optional: the CARTA tree with other input filters (`carta.check`) | `carta/check/threshold_check.csv` |
| 10 | optional: CoSpar per group of cells (`support.cospar_groups`: column, optional regular expression, values) | `cospar_groups/` |

Each step's file header (`steps/*.py`) describes its method and outputs in detail.

## Methods used (please cite)

- CARTA: Sashittal P et al. Inferring cell differentiation maps from lineage tracing data. Nat Methods 23, 532-541
  (2026). https://doi.org/10.1038/s41592-025-02903-z
- PAGA: Wolf FA et al. PAGA: graph abstraction reconciles clustering with trajectory inference through a topology
  preserving map of single cells. Genome Biol 20, 59 (2019).
- CoSpar: Wang SW, Herriges MJ, Hurley K, Kotton DN, Klein AM. CoSpar identifies early cell fate biases from
  single-cell transcriptomic and lineage information. Nat Biotechnol 40, 1066-1074 (2022).

## Contact

Qi Liu (lq2021cambridge@gmail.com)
