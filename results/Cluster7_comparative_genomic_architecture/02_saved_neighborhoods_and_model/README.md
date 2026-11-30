# Saved genome windows and BGC-Prophet

## Purpose

The baseline screen extracted ordered CDS windows around viral GT anchors and compared their representations with a frozen MIBiG atlas. These records are the source of the historical cyanophage embedding ranks and Tupanvirus saved15; later displays used different region definitions.

## Input files

| File | Description | Upstream source |
|---|---|---|
| `viral_gt_window_proteins.faa` (local supporting archive) | Window definitions or analytical boundaries | Frozen source or previous step |
| `viral_gt_window_genes.tsv` (local supporting archive) | Window definitions or analytical boundaries | Frozen source or previous step |
| [`mibig_matched_reference_metadata.tsv`](https://github.com/LanNa1229/viral-gt-research-record/blob/6fbe5e604c9bf308d8e673a60ce10ba38f11dd50/results/WP07_viral_gt_figure3C_umap_20261024/inputs/workspace/analysis/viral_glycan_benchmark_20261016/mibig_matched_reference_metadata.tsv) | Reference evidence or rank table | Frozen source or previous step |

## Analysis

The baseline run retained window tables, full protein manifests, an implementation snapshot, classifier scores, embedding rows and provenance. Its historical context includes real flanking genes and the original mask behavior. CroV and new Tupanvirus inferences follow the later unpadded CORE_ONLY convention. The source checkpoints and model settings are listed in the dependency inventory.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `__init__.py`, `analysis.py`, `extract.py`, `inference.py`, `retrieve.py`, `supplement.py`, `taxonomy.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| `viral_bgc_predictions.tsv` (local supporting archive) | Classifier output | Evidence and provenance for this step |
| [`viral_bgc_embeddings.npy`](https://github.com/LanNa1229/viral-gt-research-record/blob/6fbe5e604c9bf308d8e673a60ce10ba38f11dd50/results/WP07_viral_gt_figure3C_umap_20261024/inputs/workspace/analysis/viral_gt_mining_20261017/runs/baseline_594_v2/viral_bgc_embeddings.npy) | Saved embedding matrix | Evidence and provenance for this step |
| [`representative_neighbors_top20.csv`](https://github.com/LanNa1229/viral-gt-research-record/blob/6fbe5e604c9bf308d8e673a60ce10ba38f11dd50/results/WP07_viral_gt_figure3C_umap_20261024/original/tables/representative_neighbors_top20.csv) | Frozen research record | Evidence and provenance for this step |

## Connection to Figure 7D

The 287 representative windows and 2,502 CORE_ONLY references were reused for comparison. Window IDs and matrix row order belong to the saved manifest and are needed to reproduce lookups.

## Limitations

The shared atlas is training-reference space. Classifier scores and nearest-reference label fractions carry no reaction or product interpretation. Model weights and exact environments are external dependencies for upstream replay.
