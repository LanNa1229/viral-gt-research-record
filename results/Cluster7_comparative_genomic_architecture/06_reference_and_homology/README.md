# MIBiG chemotypes and comparative homology

## Purpose

Frozen MIBiG 3.1 records, gene coordinates and curated chemotypes supported reference selection. Comparisons kept embedding ranks, supported protein pairs, source functional categories and experimentally documented activity or chemistry in separate fields.

## Input files

| File | Description | Upstream source |
|---|---|---|
| `reference_2502_chemotype_master.tsv` (local supporting archive) | Frozen chemotype evidence | Frozen source or previous step |
| [`BGC0000780.gbk`](../06_reference_and_homology/inputs/viral_reference_bgc_synteny_manual_20261028/inputs/BGC0000780.gbk) | Versioned MIBiG record | Frozen source or previous step |
| [`BGC0000758.gbk`](../06_reference_and_homology/inputs/viral_reference_bgc_synteny_manual_20261028/inputs/BGC0000758.gbk) | Versioned MIBiG record | Frozen source or previous step |

## Analysis

The curation master records missing chemistry and distinguishes original Saccharide labels from curated categories. MMseqs2 evidence uses the saved E-value, identity, bilateral coverage and aligned-length rules. The shared giant-virus comparison preserves the exact Top-20 intersection and separately labeled Top-50 sensitivity results. Earlier systematic and three-virus comparisons are retained as decision history.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `analyze.py`, `build_reference_database.py`, `build_regions.py`, `compare_regions.py`, `complete_provenance.py`, `curate_priority_records.py`, `document.py`, `finalize_annotation_inventory.py`, `finalize_evidence.py`, `finalize_region_metadata.py`, `finish_audit.py`, `inspect_alignments.py`, `inspect_candidates.py`, `inspect_reference_evidence.py`, `inspect_sources.py`, `plot_architecture.py`, `plot_comparisons.py`, `prepare.py`, `prepare_search.py`, `rank_candidates.py`, `record_visual_qa.py`, `reference_control.py`, `reference_literature.py`, `search.py`, `select_and_order.py`, `select_plot.py`, `targeted_search.py`, `validate.py`, `validate_reference_database.py`, `validate_report.py`, `write_reports.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| [`shared_Top20_reference_ranking.tsv`](../06_reference_and_homology/results/CroV_Tupan_C7_shared_MIBiG_reference_20261029/shared_Top20_reference_ranking.tsv) | Reference evidence or rank table | Evidence and provenance for this step |
| [`shared_Top50_sensitivity_references.tsv`](../06_reference_and_homology/results/CroV_Tupan_C7_shared_MIBiG_reference_20261029/shared_Top50_sensitivity_references.tsv) | Reference evidence or rank table | Evidence and provenance for this step |
| [`candidate_supported_protein_correspondence.tsv`](../06_reference_and_homology/results/CroV_Tupan_C7_shared_MIBiG_reference_20261029/candidate_supported_protein_correspondence.tsv) | Frozen research record | Evidence and provenance for this step |

## Connection to Figure 7D

BGC0000780 provides the cyanophage molecular comparison. BGC0000758 is a capsule-associated shared embedding comparator and had zero supported selected-window matches on either side. The CroV–Tupanvirus ribbons come from direct viral–viral alignments.

## Limitations

Source products do not establish viral glycan chemistry. Derived MMseqs2 databases and large upstream files are referenced by hash where available. Redistribution review is required for third-party bulk records and weights.
