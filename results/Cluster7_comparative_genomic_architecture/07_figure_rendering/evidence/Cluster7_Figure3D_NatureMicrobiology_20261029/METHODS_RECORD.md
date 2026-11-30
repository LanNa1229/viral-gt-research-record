# Methods and provenance

## Scope
This is source-data integration and rendering, not new discovery. Existing BGC-Prophet embeddings, structural membership and MMseqs2 results were reused. No BGC-Prophet, MMseqs2, Foldseek, Leiden, UMAP, new scientific database search, commit or push was run. The article's Figure 5 image was retrieved solely for visual design inspection.

Frozen inputs were checked against their own output SHA256 manifests before copying:
- cyanophage_manual_reference_followup_20261028
- cyanophage_reference_biosynthetic_composition_20261028
- S_SKS1_Figure3D_comparative_architecture_20261028
- CroV_MIBiG_chemotype_gene_organization_20261028
- Tupanvirus_soda_lake_C7_glycan_comparison_20261029
- CroV_Tupan_C7_shared_MIBiG_reference_20261029


The frozen 2,502-reference chemotype master originates in viral_gt_reference_chemotype_curation_20261027 and is retained through its verified composition-package snapshot. Saccharide labels, curated chemotypes, chemical evidence and missing values remain independent.

## CDS and accession audit
The 138 unique genes comprise S-SKS1 20, S-PRM1 12, CroV 15, Tupanvirus 15, BGC0000780 61 and BGC0000758 15. GenBank records were parsed locally. Start/end (1-based inclusive), strand, translated sequence and source product were matched exactly to frozen crosswalks. Both original GenBank and RefSeq translations, boundaries and strands were verified for cyanophages. Viral coordinates use NC_020851.1, NC_055761.1, NC_014637.1 and NC_075039.1. Bacterial positions use MIBiG source-record coordinates, not whole-chromosome coordinates.

CroV includes E3T512-E3T526 only, excluding E3T535-537. Tupanvirus includes QKU35148-QKU35162 only; historical saved15/full26 were not substituted. QKU35148 is one 1,681-aa CDS, drawn at full source length. Its frozen encoder truncation to 1,022 aa remains in the input crosswalk and does not truncate its genomic arrow.

## Independent annotation layers
Diamonds mark exactly AGH31556, AGH31557, AGH31559, AXN58459, E3T516 and QKU35149. Frozen community C006 corresponds to established Cluster 7; no new structural alignment is claimed. AGH31555 is the older C001 anchor, not C7. QKU35150 is the older representative anchor, distinct from QKU35149.

Solid fills use source annotations/automated source domains or frozen structural-fold evidence, not experimental activity. Manual predictions are pale and diagonally hatched; published predictions are pale and dotted. Conflicting AGH31555 and QKU35154 functions are grey and hatched. Other/unresolved genes are grey. Frozen multilabel categories are retained; the first applicable display category is GT, precursor/redox, tailoring, assembly/export. Generic redox-family annotations do not establish nucleotide-sugar specificity. Sulfate adenylyltransferase QKU35151 is grey because sulfate activation is distinct from nucleotide-sugar precursor chemistry. Manual new-CAZy-family claims remain unverified. No viral enzyme activity is reported as experimentally established.

BGC0000780 retains O&K-antigen and curated Other cell-surface glycan; it is not exclusively O-antigen. BGC0000758 retains capsule chemotype and the cap1N/O type8 versus other-CDS type1 source-label discrepancy. No serotype-specific structure is inferred. Frozen chemical composition and structure fields for both references remain NOT_REPORTED.

## Frozen alignment reuse
Existing support criteria are E <=1e-5, identity >=20%, aligned length >=80 aa and bilateral coverage >=50%; domain support alternatively requires aligned length >=100 aa, maximum coverage >=50%, minimum coverage >=20%. Original evidence tiers are unchanged. Coverage uses AA endpoints/full length; identity is nident/alnlen. Both partners >=80% defines the near-full display class. Supported bilateral alignments below 80% remain partial-coverage ribbons.

All ten S-SKS1 and four S-PRM1 BGC0000780 alternatives are retained. For the main panel, pairs are sorted by ascending E, descending bit score and identifiers, then accepted only if neither protein has already been used in that virus-reference comparison. This yields six S-SKS1 and three S-PRM1 pairs. It is a display rule, not orthology inference, an optimized similarity score or a reaction count. Repeated bacterial partners across viruses are not independent reactions. BGC0000787/WbiQ and BGC0000788/WbdN/Fcl evidence remains in the full frozen snapshot and a dedicated retained-evidence table.

Both giant-virus pairs are retained: QKU35155-E3T520 is near-full; QKU35160-E3T513 is partial and opposite in orientation. No BGC0000758 ribbon and no C7-to-C7 sequence ribbon is created.

AA a..b maps to half-open genomic boundaries start+codon_offset+3(a-1) through start+codon_offset+3b on positive strands, or end+1-codon_offset-3(a-1) through end+1-codon_offset-3b on negative strands. Matching N/C boundaries are connected, producing inverted ribbons for opposite strands. Ribbons depict aligned-span envelopes, not individual gaps or nucleotide alignments.

## Embedding versus displayed intervals
S-SKS1's displayed 20 overlaps 14 genes of its frozen 15 input; S-PRM1's displayed 12 overlaps 11. The S-SKS1 bracket marks only that overlap. AGH31567/568 are manual-extension proteins. No cosine is assigned to a modified interval.

The reference table preserves S-SKS1/BGC0000780 rank 8, cosine 0.9884224698472963; S-PRM1 rank 4, cosine 0.9875971547740497; CroV Tile01/BGC0000758 rank 5, cosine 0.8382447373301742; Tupan first15 rank 10, cosine 0.9818868876513261. Saccharide P@10 summarizes reference labels, not activity or glycan-product probability.

## Rendering
Main artwork is 183 x 118 mm, with separate labeled track scales and native order/strand. Four BGC0000780 segments contain displayed partners plus one source-CDS flank on each side, merging adjacent intervals. Gaps use // marks and original coordinate ranges; one nucleotide scale applies across these segments. Full 61 was tested at main-panel width and is retained in Supplementary C with all 14 cyanophage alternatives.


Matplotlib exports editable SVG text and embedded TrueType vector PDF (fonttype 42), Arial 5–7 pt. No track is rasterized. PNGs are 450 dpi. VersionA separates the capsule comparator; B draws the same full 15 CDS as a third full-width track, without bacterial ribbons.

The original design follows the broad arrow/ribbon grammar of [Flamholz et al., Fig.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC11311208/figure/F5/) (doi:10.1038/s41564-023-01584-8), without tracing or copying artwork. Export choices follow the [Nature figure guide](https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/).

## Reproducibility
execute_stage.py captures commands, script snapshots, stdout/stderr and timing. Inputs and outputs are SHA256-manifested. QC checks membership, native coordinates, exact metrics, pair uniqueness, genomic endpoints, segment breaks, PDF dimensions/fonts/vector content and source immutability. Visual receipts identify reviewed renders. The output manifest excludes itself and its seal to avoid circular hashing; PACKAGE_SEAL.json records the manifest hash.
