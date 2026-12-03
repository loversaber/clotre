# clotre

**clo**ne to **tre**e: clotre goes from clones to a cell differentiation tree. In a clonal (lineage tracing)
single-cell dataset, such as LARRY barcoding, the cells of one clone come from the same starting cell, so the cell
types that share clones show how the cells differentiate. clotre turns this into a tree of the cell types. It is a
pipeline around three published methods; it adds no new method of its own:

- **CARTA**: progenitor types and their tree, from which fates the clones share (clonal);
- **PAGA**: which cell populations are connected in gene expression (no barcodes);
- **CoSpar**: how strongly fates share clones (clonal fate coupling).

From the three methods clotre makes:

1. candidate edges between populations, each with its evidence;
2. a consensus fate tree;
3. a transition graph, which can be used for clonal kinetics with [clokin](https://github.com/loversaber/clokin)
   (CLADES).

## Install

clotre is a set of scripts, not a package: clone it and run `run.py`. It needs three conda environments, because
CARTA and CoSpar need older Python versions than the main one. `run.py` runs in `clotre_main` and starts CARTA and
CoSpar in their own environments.

| environment | runs | main packages |
|---|---|---|
| `clotre_main` | `run.py`; PAGA and the other steps (1, 3, 4, 6-8) | python 3.11, scanpy 1.11 |
| `clotre_carta` | CARTA (steps 2, 9) | python 3.10, gurobipy 11.0 (needs a [Gurobi licence](https://www.gurobi.com/academia/), free for academics) |
| `clotre_cospar` | CoSpar (steps 5, 10) | python 3.9, cospar 0.5.0 |

The files in `envs/` give the exact package versions clotre was run with (`<name>.conda.txt`: conda packages,
`<name>.pip.txt`: pip packages). The conda files are for Linux x86-64 only.

```bash
# 1. clotre
git clone https://github.com/loversaber/clotre
cd clotre

# 2. the three environments
for e in main carta cospar; do
  conda create -y -n clotre_$e --file envs/$e.conda.txt
  conda run -n clotre_$e pip install --no-deps -r envs/$e.pip.txt
done

# 3. CARTA, at the version used
git clone https://github.com/raphael-group/CARTA ../CARTA
git -C ../CARTA checkout cd5733c9
```

Then set in your config (see `examples/cord_blood/config.yaml`, section `tools`):

- the python of each environment: `tools.python`, `tools.carta_python`, `support.cospar_python` (find them with
  `conda run -n clotre_main which python`, and the same for `clotre_carta` and `clotre_cospar`);
- the CARTA folder (`tools.carta_dir`) and the Gurobi licence file (`tools.gurobi_license`);
- for SLURM: your CPU account and partition (`tools.slurm_cpu_account`, `tools.slurm_cpu_partition`).

## Run

```bash
conda activate clotre_main
python run.py tree <config>      # steps 1-8 (a SLURM CPU job; add --here to run in this shell)
python run.py status <config>    # progress of a SLURM run: job states, finished steps, outputs made so far
python run.py export <config>    # main results -> results/tree/ next to the config
python run.py check <config>     # optional: CARTA with other input filters (step 9)
python run.py groups <config>    # optional: CoSpar per group of cells, e.g. tissue (step 10)
```

All paths in a config are relative to the config's folder. All outputs go to `work/` there; `export` copies the
main ones to `results/tree/`. A config can start with `base: <other config>` and change only some settings, e.g. a
private copy with your `tools` paths.

## Example: CLADES cord blood data

`examples/cord_blood/` runs clotre on the human cord blood LARRY data published with
[CLADES](https://github.com/StatBiomed/clonaltrans) (days 3, 10 and 17; 24,885 cells, 3,246 clones).

The input files are already in `examples/cord_blood/inputs/`, so you can run the example straight away. They were
made by `examples/cord_blood/prepare_input.py` from the processed data on figshare
(https://doi.org/10.6084/m9.figshare.27908142, `CordBlood_Refine`, CC BY 4.0) and the CLADES graph
(github.com/StatBiomed/clonaltrans, release v1.2.0, MIT licence); you only need it to remake them:

```bash
python examples/cord_blood/prepare_input.py <folder with adata_cord_blood_as_submitted.h5ad> <clonaltrans folder>
```

To run the example, set the `tools` paths in `examples/cord_blood/config.yaml`, then:

```bash
cd examples/cord_blood
python ../../run.py tree config.yaml --here   # a few minutes
python ../../run.py export config.yaml
```

`results/tree/` has the outputs of this run (see [Results](#results)).

## Your data

You need two input files and a config. Start from `examples/cord_blood/config.yaml`.

| input | content | example (cord blood) |
|---|---|---|
| `inputs.cells` (parquet) | one row per cell: clone (`columns.clone`; empty, `nan` or `None` = no barcode), cell type (`columns.celltype`), timepoint (`columns.timepoint`), and the UMAP (`columns.umap`, for the PAGA figure) | `inputs/cells.parquet`: 24,885 cells, 14,133 of them barcoded (3,246 clones); columns `clone`, `celltype`, `timepoint`, `UMAP1`, `UMAP2` |
| `support.pca` (parquet) | a PCA (or Harmony) of the same cells in the same order, for PAGA and CoSpar | `inputs/pca.parquet`: the published `X_pca`, 50 components |

Settings to choose (the last column is what the cord blood example uses):

| config | meaning | example (cord blood) |
|---|---|---|
| `cell_filter` | cells to keep (column: value) | `{}`: all cells |
| `timepoints` | timepoint names in the cell table and their days | `Day3: 3`, `Day10: 10`, `Day17: 17` |
| `populations` | populations (cell types merged into each); the first one is the root | the 12 published cell types, one population each; root `HSC/MPP 1` |
| `terminal` | populations at the end of differentiation | Mast cell, Late Erythroid, Monocyte, DC |
| `carta.fates` | cell type -> fate (`Undifferentiated` = not a fate, e.g. progenitors) | 4 fates: Erythroid (Early, Mid, Late Erythroid), Mast, Monocyte (Mono precur, Monocyte), DC (DC precursor, DC); HSC/MPP 1, HSC/MPP 2, MEMP and NMP `Undifferentiated` |
| `carta.threshold` | fate profiles seen in fewer clones are left out of CARTA (1 = CARTA's default: none) | `1` |
| `carta.kmax`, `carta.k` | sweep k = 1..kmax progenitors; k of the tree (`elbow` = kneedle choice) | `4`, `elbow` |
| `support.cospar_times` | CoSpar on all timepoints pooled (`all`, used for the tree) and on single timepoints | `[all, Day3, Day10, Day17]` |
| `edges.*` | candidate edges and evidence thresholds (see `steps/06_edges.py` and `steps/08_consensus.py`) | `paga_candidate: 0.15`, `paga_support: 0.10`, `min_d3_clones: 20`, `clonal_support: 0.05`, `informative_clones: 50`, `informative_target_cells: 500` |
| `edges.previous_graph` | optional: a graph table whose edges are also candidates, e.g. from an earlier analysis | `inputs/clades_graph.csv`: the CLADES v1.2.0 cord blood graph |
| `colors`, `abbr`, `hierarchy_order` | optional: population colours, short names and left-to-right order in the plots | `colors` and `abbr` set (e.g. `Late Erythroid: EryL`); `hierarchy_order` not set |

## Steps

| step | method | what it does | writes (`work/`) |
|---|---|---|---|
| 1 | CARTA | clone x fate matrix (a clone has a fate if it has at least `carta.min_cells_per_fate` cells of it) | `carta/clone_type_mat.csv`, `profiles.csv` |
| 2 | CARTA | CARTA integer program (tree mode) for k = 1..kmax | `carta/sweep/` |
| 3 | CARTA | discrepancy against k, elbow, tree at the chosen k | `carta/pareto.pdf`, `tree_k<k>.pdf`, `tree_k<k>_progenitors.csv` |
| 4 | PAGA | connectivity between populations (kNN graph on the PCA) | `support/paga_connectivity.csv`, `paga_umap.pdf` |
| 5 | CoSpar | fate coupling (source `X_clone`), between fates and between populations, pooled and per timepoint | `support/cospar_coupling_*.csv` |
| 6 | all | candidate edges (PAGA links and the edges of `edges.previous_graph`), each with its evidence: share of A's first-timepoint clones with cells in B later, PAGA connectivity, and a status (agree, clonal only, PAGA only, ...) | `support/edges.csv`, `potency.csv` |
| 7 | all | fate similarity of each method and its average-linkage tree | `support/trees.pdf`, `fate_similarity_*.csv` |
| 8 | all | consensus fate tree (mean of the methods' ranked similarities) and transition graph | `support/consensus_tree.pdf`, `transition_graph.csv`, `transition_tree.pdf`, `transition_edges.csv` |
| 9 | CARTA | optional: the CARTA tree with other input filters (`carta.check`) | `carta/check/threshold_check.csv` |
| 10 | CoSpar | optional: CoSpar per group of cells (`support.cospar_groups`: column, optional regular expression, values) | `cospar_groups/` |

Each step's file header (`steps/*.py`) describes its method and outputs in detail.

## Results

`python run.py export <config>` copies the main results to `results/tree/`:

| file | content |
|---|---|
| `carta/choice_of_k.pdf` | CARTA discrepancy against the number of progenitors k, and the chosen k |
| `carta/tree.pdf`, `carta/progenitors.csv` | CARTA tree at the chosen k, and its progenitor types |
| `carta/threshold_check.csv` | optional (step 9): the CARTA tree with other input filters |
| `paga/connectivity.csv`, `.pdf`, `paga_umap.pdf` | PAGA connectivity between populations, and on the UMAP |
| `cospar/coupling_fates_<time>.csv` | CoSpar fate coupling between fates (`all` = timepoints pooled) |
| `cospar/coupling_populations_<time>.csv` | CoSpar fate coupling between populations |
| `cospar/by_group/` | optional (step 10): CoSpar per group of cells |
| `consensus/fate_trees_carta_cospar_paga.pdf` | the fate tree of each method |
| `consensus/consensus_tree.pdf` | consensus fate tree, and the transition graph on the PAGA layout |
| `consensus/candidate_edges.csv` | every candidate edge with its evidence and status |
| `consensus/transition_graph.csv`, `.pdf` | the transition graph (source x target, 1 = edge; the CLADES graph table format) |

## Citation

If you use clotre, please cite the three methods it runs: CARTA (Sashittal et al., Nat Methods 2026), PAGA (Wolf et
al., Genome Biol 2019) and CoSpar (Wang et al., Nat Biotechnol 2022).

## Contact

Qi Liu (lq2021cambridge@gmail.com)
