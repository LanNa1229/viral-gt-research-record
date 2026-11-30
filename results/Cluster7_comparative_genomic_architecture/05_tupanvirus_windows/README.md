# Tupanvirus saved15, first15, full26 and envelope

## Purpose

The Tupanvirus study reconciled supplied annotations against NC_075039.1 and KY523104.2 and resolved the earlier confusion between an embedding and a genomic envelope. QKU35149 is the displayed Cluster 7 member. QKU35150 is the historical representative anchor.

## Input files

| File | Description | Upstream source |
|---|---|---|
| `Tupan_original_saved15_input_manifest.tsv` (local supporting archive) | Input order and provenance | Frozen source or previous step |
| [`Tupan_C7_first15_input_manifest.tsv`](../05_tupanvirus_windows/evidence/Tupanvirus_soda_lake_C7_glycan_comparison_20261029/Tupan_C7_first15_input_manifest.tsv) | Input order and provenance | Frozen source or previous step |
| `Tupan_full26_input_manifest.tsv` (local supporting archive) | Input order and provenance | Frozen source or previous step |

## Analysis

The saved15 vector was recovered from baseline row 679 for QKU35143–QKU35157. The first15 and full26 inputs were embedded using their ordered real CDSs and frozen unpadded CORE_ONLY code. The 21-CDS QKU35139–QKU35159 envelope was used as genomic and homology context and has no verified vector. Exact matrices, masks, scores, rank tables and coverage outcomes are preserved.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `compare_embeddings.py`, `document.py`, `fetch_sources.py`, `finalize_evidence.py`, `finalize_package.py`, `homology_repertoire.py`, `infer.py`, `inspect_sources.py`, `plot.py`, `polish_text.py`, `prepare.py`, `record_visual_review.py`, `search_missing.py`, `specialist_sources.py`, `validate_graphics.py`, `validate_numeric.py`, `verify_manual_examples.py`, `write_final_methods.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| `Tupan_prior21_genomic_envelope_without_embedding.tsv` (local supporting archive) | Saved embedding matrix | Evidence and provenance for this step |
| `Tupan_all2502_reference_ranks.tsv` (local supporting archive) | Reference evidence or rank table | Evidence and provenance for this step |
| [`Tupan_CroV_direct_sequence_alignments.tsv`](../05_tupanvirus_windows/results/Tupanvirus_soda_lake_C7_glycan_comparison_20261029/Tupan_CroV_direct_sequence_alignments.tsv) | Saved protein alignment evidence | Evidence and provenance for this step |

## Connection to Figure 7D

The panel displays first15 QKU35148–QKU35162. Its BGC0000758 neighbor ranks tenth. Two direct comparisons with CroV support one near-full alignment and one opposite-strand partial alignment.

## Limitations

QKU35148 is drawn at its full source length. Its encoded input used the first 1,022 residues. Manual new CAZy family assignments remain hypotheses.
