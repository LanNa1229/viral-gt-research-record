# Source data dictionary

## Gene tables
One row per unique CDS across the six selected units (138 rows). Coordinates use 1-based inclusive start/end; strand is +1 or -1. Source organism, genome and protein aliases, AA sequence/length/SHA, raw source qualifiers and original annotations are independent from manual hypotheses, published predictions, structural membership and activity evidence. The annotation table includes full translations and frozen evidence rows; the coordinate table omits large sequence/qualifier fields. Supported partner lists explicitly refer to selected panel comparisons, not all searched BGCs.

display_category is a visual projection of possibly multilabel source evidence, not a measured activity. display_evidence_layer separates source annotation/frozen fold, published prediction, manual prediction, conflict and unresolved. Source categories include broad redox families. Source evidence is not catalytic validation.

## Homology table
16 frozen supported pairs. Raw query/target IDs and MMseqs2 fields remain unchanged. identity_exact, query_coverage_exact and target_coverage_exact are fractions, not percentages. qstart/qend and tstart/tend are 1-based inclusive amino-acid coordinates. N_nt and C_nt_exclusive are directional, half-open genomic boundaries; the C boundary can be numerically lower on a negative strand. near_full_both80 means both endpoint coverages >=0.8. display_main selects 11 nonredundant-within-virus pairs. Orthology is not inferred. Partial coverage can still have the frozen SUPPORTED_BILATERAL evidence tier.

## Membership
Six independently established C006/Cluster7 memberships. The display symbol is separate from gene fill and does not assert experimentally characterized enzyme activity.

## Reference and embedding tables
Two reference rows preserve original source products, source classes, curated chemotypes, chemical-evidence fields and missing values. Four embedding rows associate each chosen virus/window with its comparator. Cosines refer to the original frozen input, never to altered display intervals. Original Saccharide labels are independent of curated chemotypes; P@10 is a proportion of reference labels.

## Render geometry
results/plotted_gene_geometry.tsv records arrows in millimetres; results/plotted_ribbon_geometry.tsv records oriented AA-span endpoints; results/plotted_genomic_segments.tsv records native ranges and scale factors. Version A/B each display 92 arrows, but the complete source inventory retains 138 genes. Supplementary C displays the full 93-gene cyanophage/reference comparison. The visual // gap is not a nucleotide interval and does not imply adjacency.
