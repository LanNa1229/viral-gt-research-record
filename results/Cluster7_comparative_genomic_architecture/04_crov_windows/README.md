# CroV windows and boundary sensitivity

## Purpose

The CroV studies matched 35 supplied protein annotations to NC_014637.1, tested a Cluster 7 centered 15-CDS window and five 15-CDS tiles spaced by five genes, then compared full34 and full35 boundary definitions.

## Input files

| File | Description | Upstream source |
|---|---|---|
| [`CroV_NC_014637.1.gb`](../04_crov_windows/inputs/CroV_MIBiG_chemotype_gene_organization_20261028/inputs/CroV_NC_014637.1.gb) | Versioned genomic source record | Frozen source or previous step |
| `ordered_35_protein_vectors.npy` (local supporting archive) | Saved protein-vector matrix | Frozen source or previous step |
| `CroV_window_definitions.tsv` (local supporting archive) | Window definitions or analytical boundaries | Frozen source or previous step |

## Analysis

Frozen unpadded CORE_ONLY inference retained ordered accessions, pooled embeddings, masks, per-gene inputs and classifier-head outputs. The Full34/Full35 run used the documented resolution of the original 128-position request. Separate protein, composition and source-coordinate files preserve the evidence from the broad manual locus.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `compare.py`, `document.py`, `embedding_compare.py`, `enrich_provenance.py`, `finalize.py`, `homology_composition.py`, `infer.py`, `organization.py`, `plot.py`, `prepare.py`, `search_missing.py`, `validate.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| `CroV_frozen_CORE_ONLY_320D_embeddings.npy` (local supporting archive) | Saved embedding matrix | Evidence and provenance for this step |
| `CroV_full35_CORE_ONLY_embedding.npy` (local supporting archive) | Saved embedding matrix | Evidence and provenance for this step |
| `CroV_full34_CORE_ONLY_embedding.npy` (local supporting archive) | Saved embedding matrix | Evidence and provenance for this step |
| `CroV_all2502_reference_cosine_ranks.tsv` (local supporting archive) | Reference evidence or rank table | Evidence and provenance for this step |

## Connection to Figure 7D

The panel uses Tile01 E3T512–E3T526, which contains E3T516. BGC0000758 is its fifth reference neighbor. Tile04 contains Kdo-associated candidates outside the plotted interval and represents a separate biosynthetic context.

## Limitations

Overlapping windows are dependent. Full34, Full35 and Tile04 are sensitivity and context records. The source records distinguish manual folds from established Cluster 7 membership.
