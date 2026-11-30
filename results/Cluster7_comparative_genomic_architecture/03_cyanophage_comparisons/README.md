# Cyanophage windows and protein evidence

## Purpose

The study compared manually reviewed S-SKS1 and S-PRM1 intervals against the saved representative windows and available MIBiG protein evidence. The displayed regions span 20 and 12 genes and overlap 14 and 11 CDSs of the respective original 15-gene inputs.

## Input files

| File | Description | Upstream source |
|---|---|---|
| `cyanophage_annotations_combined.tsv` (local supporting archive) | Frozen research record | Frozen source or previous step |
| `NC_020851.1.gb` (local supporting archive) | Versioned genomic source record | Frozen source or previous step |
| `NC_055761.1.gb` (local supporting archive) | Versioned genomic source record | Frozen source or previous step |

## Analysis

The frozen crosswalk checks original GenBank and RefSeq accessions, native coordinates and translations. Prior alignments and bounded searches supplied protein evidence. Annotation modules, repertoire similarities, curated chemistry and direct matches were compiled in separate stages. The earlier S-SKS1-only figure is an archived design predecessor.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `analyze.py`, `direct_check.py`, `document.py`, `finalize_metadata.py`, `finish_evidence.py`, `inspect_evidence.py`, `integrate.py`, `plot.py`, `prepare.py`, `shortlist_plot.py`, `validate.py`, `validate_report.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| [`S_SKS1_S_PRM1_verified_manual_crosswalk.tsv`](../03_cyanophage_comparisons/results/cyanophage_manual_reference_followup_20261028/S_SKS1_S_PRM1_verified_manual_crosswalk.tsv) | Verified accession/coordinate mapping | Evidence and provenance for this step |
| [`cyanophage_reference_protein_homology.tsv`](../03_cyanophage_comparisons/results/cyanophage_manual_reference_followup_20261028/cyanophage_reference_protein_homology.tsv) | Saved homology evidence | Evidence and provenance for this step |
| [`reference_BGC_composition_ranking.tsv`](../03_cyanophage_comparisons/results/cyanophage_reference_biosynthetic_composition_20261028/reference_BGC_composition_ranking.tsv) | Reference evidence or rank table | Evidence and provenance for this step |

## Connection to Figure 7D

BGC0000780 supports six displayed S-SKS1 pairs and three S-PRM1 pairs. The source retains ten and four supported alternatives. Two strong precursor-family matches lie in the S-SKS1 manual extension. BGC0000787 and BGC0000788 remain comparators in the underlying record.

## Limitations

An embedding score belongs to the original saved input. The manual hypotheses and homologous families do not establish catalytic activity or glycan chemistry.
