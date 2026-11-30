# Figure 7D artwork and source data

## Purpose

The sealed October Figure 3D package contains the artwork now designated Figure 7D. Version A uses separate bacterial comparator framing on the right. Version B and Supplementary C document the alternate layout and full cyanophage reference context.

## Input files

| File | Description | Upstream source |
|---|---|---|
| [`Figure3D_gene_annotation_evidence.tsv`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_gene_annotation_evidence.tsv) | Frozen research record | Frozen source or previous step |
| [`Figure3D_homology_ribbons.tsv`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_homology_ribbons.tsv) | Saved homology evidence | Frozen source or previous step |

## Analysis

Original render.py reads two saved source tables. It draws native CDS spans, six independent Cluster 7 diamonds and residue-bounded ribbons, then exports editable SVG, vector PDF and PNG. The other source tables preserve coordinates, membership, bacterial metadata and embedding provenance. The portable launcher invokes the historical renderer in a disposable directory.

**Historical code and commands.** See the [execution index](../EXECUTION_INDEX.tsv) for this step. Unmodified script and log copies available for local review are indexed in the full archival manifest. Files retained only for review have their original accessions and names preserved.

Historical scripts documented for this stage include `document.py`, `enrich_source_tables.py`, `finalize_records.py`, `prepare.py`, `preview.py`, `render.py`, `validate.py`. See the [script destination ledger](../EXECUTED_SCRIPT_DESTINATIONS.tsv) for command evidence and checksum identities.

## Output files

| File | Description | Use |
|---|---|---|
| [`Figure3D_Cluster7_MAIN.pdf`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_Cluster7_MAIN.pdf) | Structural membership or source crosswalk | Evidence and provenance for this step |
| [`Figure3D_Cluster7_MAIN.svg`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_Cluster7_MAIN.svg) | Structural membership or source crosswalk | Evidence and provenance for this step |
| [`Figure3D_Cluster7_MAIN.png`](../07_figure_rendering/results/Cluster7_Figure3D_NatureMicrobiology_20261029/Figure3D_Cluster7_MAIN.png) | Structural membership or source crosswalk | Evidence and provenance for this step |

## Connection to Figure 7D

The preserved main artwork has a width of 183 mm. The historical six figure tables, main artwork and methods are copied as original bytes. The supplementary design and published visual reference are preserved separately for local review.

## Limitations

The artwork retains its original Figure3D filenames. The archive maps the manuscript designation to the frozen local artwork; the assembled current manuscript itself is outside this record.
