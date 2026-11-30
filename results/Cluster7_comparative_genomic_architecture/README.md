# Cluster 7 comparative genomic architecture

Figure **7D** in the current Viral GT manuscript was developed locally as **Figure 3D**. The workflow compares glycosyltransferase-like Cluster 7 neighborhoods in S-SKS1, S-PRM1, CroV and Tupanvirus soda lake. Structural membership, genomic proximity, reference embedding similarity, sequence alignments and enzyme annotations are recorded as distinct evidence.

| Step | Role |
|---|---|
| [1 Structural membership and accession mapping](01_structural_membership/README.md) | The panel highlights AGH31556, AGH31557, AGH31559, AXN58459, E3T516 and QKU35149. |
| [2 Saved genome windows and BGC-Prophet](02_saved_neighborhoods_and_model/README.md) | The 287 representative windows and 2,502 CORE_ONLY references were reused for comparison. |
| [3 Cyanophage windows and protein evidence](03_cyanophage_comparisons/README.md) | BGC0000780 supports six displayed S-SKS1 pairs and three S-PRM1 pairs. |
| [4 CroV windows and boundary sensitivity](04_crov_windows/README.md) | The panel uses Tile01 E3T512–E3T526, which contains E3T516. |
| [5 Tupanvirus saved15, first15, full26 and envelope](05_tupanvirus_windows/README.md) | The panel displays first15 QKU35148–QKU35162. |
| [6 MIBiG chemotypes and comparative homology](06_reference_and_homology/README.md) | BGC0000780 provides the cyanophage molecular comparison. |
| [7 Figure 7D artwork and source data](07_figure_rendering/README.md) | The preserved main artwork has a width of 183 mm. |

Structural assignments and verified accession maps define the anchors. The saved representative inputs supply the original embedding ranks. Manual crosswalks and the independent CroV and Tupanvirus windows support context comparisons. Frozen MIBiG annotations and protein alignments feed comparator selection. The figure stage reads archived results without performing inference or searches.

## Access and archival status

This GitHub directory contains the main artwork, six source tables, the renderer and selected supporting records. The pinned atlas and representative-window files linked below are already available in the shared repository.

The full 402 MB review archive is retained locally. It includes historical source snapshots, command logs, negative and alternative results, and additional design variants. No Figure 7D Zenodo deposit has been made. The planned deposit requires redistribution and privacy review. An assigned Zenodo destination records a preservation plan and has no download link yet.

The [file destination ledger](REPRODUCIBILITY_DESTINATIONS.tsv) provides checksums, current repository locations and external retrieval instructions. The [script destination ledger](EXECUTED_SCRIPT_DESTINATIONS.tsv) links recoverable invocations, snapshots and methods evidence to their archived script identities. The absolute-path inventory and the detailed Zenodo review list are maintained locally.

## Reproduce the artwork from saved results


Run `python replay_figure7d.py /path/to/new-output` from this directory. The launcher is new archival code. It copies and runs the saved historical render.py and common.py in temporary storage. The two render input tables are supplied here. The historical run used Python 3.12.14, Matplotlib 3.11.1, NumPy 2.3.5 and Arial. Exact raster rendering depends on the font and plotting backend. The original package also used pypdf 6.10.0, ReportLab 4.4.9 and Poppler for PDF review and validation.

## Reproduce upstream steps

Read the individual stage documentation and the [execution index](EXECUTION_INDEX.tsv). For original replay, reconstruct the historical path layout from the local manifest and consult original command JSONs, logs and resource manifests. Historical scripts preserve their original absolute paths and are separate from the new replay launcher. Upstream runtime samples include PyTorch/ESM2, the frozen BGC-Prophet classifier, MIBiG 3.1 and MMseqs2 revision 85fb949328613918c6ce715c3ac2b5a97e2e85c8. Use the recorded versions and corresponding checksums. This archive verifies evidence and figure replay. It does not assert that the complete upstream pipeline has been rerun.

## Shared records

- [MIBiG atlas](https://github.com/LanNa1229/viral-gt-research-record/tree/6fbe5e604c9bf308d8e673a60ce10ba38f11dd50/results/WP07_mibig_reference_atlas)
- [Representative-window archive and dependency manifests](https://github.com/LanNa1229/viral-gt-research-record/tree/6fbe5e604c9bf308d8e673a60ce10ba38f11dd50/results/WP07_viral_gt_figure3C_umap_20261024)
- [Shared file references](SHARED_DEPENDENCIES.tsv) and [GitHub payload SHA-256 inventory](SHA256SUMS.tsv)
- [Project software archive](https://doi.org/10.5281/zenodo.23626496) and [project datasets](https://doi.org/10.5281/zenodo.23626546). These are linked from the research-record README. A separate Figure 7D deposit has not been established.
