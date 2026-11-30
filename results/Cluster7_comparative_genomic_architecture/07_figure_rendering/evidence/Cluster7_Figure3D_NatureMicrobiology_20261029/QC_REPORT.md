# Scientific and visual QC

**PASS: 1,903 automated checks, zero failures.** The final PDF/PNG exports were visually inspected at editing resolution, final-width raster previews and as an unchanged 183-mm panel placed on an A4 manuscript page. Version A is the selected main artwork.

## Scientific checks
- 24 source files were checked against their frozen packages' SHA256 manifests; snapshots and original sources still match.
- 138 source CDSs were matched to frozen/source coordinates, strands, translations and annotations. Complete bacterial source inventories contain 61 and 15 CDSs.
- Main A/B each display 92 CDSs: 62 viral, 15 capsule-reference and 15 CDSs in the four selected O&K-reference segments. The 46 omitted BGC0000780 CDSs remain in source tables and the full-context supplementary figure.
- Exactly six C7 diamonds are present in each main alternative. AGH31555/QKU35150 are not falsely marked; no outside-window CroV Kdo genes are included.
- All 16 supported alignment records are preserved:10 S-SKS1, 4 S-PRM1 and 2 giant-virus pairs. Main 11 comprise 6+3+2 disjoint-within-comparison pairs.
- Every main ribbon is tied to a frozen record. Identity, lengths, AA endpoints, coverage, E-value, bits and evidence tier match exactly. N/C genomic endpoints and inversions were independently checked.
- BGC0000758 has no viral sequence ribbons. No C7-to-C7 sequence link was invented.
- Original embedding scopes, classes/chemotypes and NOT_REPORTED chemical fields are retained.

## Artwork checks
- MAIN/Alternative A are byte-identical PDF, SVG and PNG copies.
- A/B dimensions 183 x 118 mm; expanded C 183 x 164 mm.
- PDF text is editable/extractable, Arial TrueType is embedded, every annotation is 5-7 pt, and all four final PDFs/SVGs contain zero raster images.
- SVG IDs confirm gene, marker and ribbon counts. Arrow widths scale linearly with actual CDS lengths.
- Four BGC0000780 source ranges are 4692-7425,16780-20137,31133-37201, 40465-43960 (1-based inclusive). All breaks are marked; source order is preserved.
- Text-bound checks find zero overlapping text boxes and no out-of-page labels.
- Actual PDF renders show legible selective labels, consistent colors, no truncation and a clearly separated capsule comparator. The partial giant-virus link remains visible with dashed boundaries.
- The full 61 half-width layout trial is retained under qc/; its denser arrows/labels justify the explicitly segmented main reference.
- Main legend is 138 words. All eight editorial questions are addressed.

## Evidence limits
Source/fold assignments, published predictions and manual hypotheses remain distinct. They do not establish catalytic activity, orthology, conserved pathways, glycan structures or product probabilities. S-SKS1 strong precursor relationships include proteins outside its original embedding input. The capsule source type1/type8 annotation conflict and both references' missing frozen chemistry remain unresolved and disclosed.

See CHECKS.tsv, VALIDATION.json, PDF_VALIDATION.json, PDF_RENDER_RECORDS.json and VISUAL_REVIEW.json under qc/ for inspectable records. No new inference/search, commit or push occurred.
