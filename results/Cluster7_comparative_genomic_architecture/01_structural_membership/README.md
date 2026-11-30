# Structural membership and accession mapping

## Purpose

The four viral loci were chosen around proteins previously assigned to structural Cluster 7. The historical original15, the core14 intersection and the expanded23 candidate set are separate records. C006 is a run-specific community label and is broader than the set highlighted in the panel.

## Input files

| File | Description | Upstream source |
|---|---|---|
| [`Cluster7_core14_ids.txt`](../01_structural_membership/inputs/viral_gt_VC_chemotype_structural_mapping_20261027/inputs/Cluster7_core14_ids.txt) | Structural membership or source crosswalk | Frozen source or previous step |
| `Cluster7_all_GT_verified_cases.tsv` (local supporting archive) | Structural membership or source crosswalk | Frozen source or previous step |
| `Figure2_nodes_all.csv` (local supporting archive) | Frozen research record | Frozen source or previous step |

## Analysis

The structural mapping linked saved Figure 2 node assignments to accession aliases and genomic loci. The November membership and Cytoscape audits postdate the figure and clarify the provenance of the tags. Their scripts are retrospective records. The July structural analysis and archived data are linked from the historical membership audit.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `audit.py`, `cluster7_secondary_inventory.py`, `common.py`, `experiment1.py`, `experiment2_3.py`, `inspect_session.py`, `plot_case_study.py`, `plot_experiment1.py`, `plot_experiment2.py`, `plot_reviewed_chemistry.py`, `run_stage.py`, `seal_package.py`, `supplementary_summaries.py`, `validate_independent.py`, `write_documentation.py`, `write_scientific_report.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| [`Figure3D_cluster7_membership.tsv`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_cluster7_membership.tsv) | Structural membership or source crosswalk | Evidence and provenance for this step |
| `membership_history.tsv` (local supporting archive) | Frozen research record | Evidence and provenance for this step |
| `exact_reconstruction.tsv` (local supporting archive) | Frozen research record | Evidence and provenance for this step |

## Connection to Figure 7D

The panel highlights AGH31556, AGH31557, AGH31559, AXN58459, E3T516 and QKU35149. All six assignments are inherited from the frozen analysis.

## Limitations

The exact original decision rule for the tag expansion was not recovered. The audits cannot recover intent or turn an expanded tag into a catalytic assignment.
