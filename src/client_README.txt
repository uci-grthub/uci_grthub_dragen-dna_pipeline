Whole-genome sequencing of organoids PT2 and PT5: somatic variant results
(GRCh38 / hg38; Illumina DRAGEN 4.4.7 tumor-only; Nirvana annotation)

Start here
  pi3k_rasmapk_summary.pdf    Short summary: PI3K and RAS/MAPK pathway genes per sample
  pi3k_rasmapk_summary.xlsx   Same results as a spreadsheet
  analysis_report.pdf         How the analysis was done: steps, sequencing quality,
                              filtering, software and database versions, methods text

Per sample (PT2/, PT5/)
  <sample>.variants.xlsx      Excel workbook. The README sheet explains the columns.
                                Candidates   = rare protein-altering variants (short list)
                                All variants = every high-quality call, one row each
  <sample>.candidates.csv     Candidates sheet as plain CSV
  <sample>.all_variants.csv   All variants sheet as plain CSV
  <sample>.annotated.vcf.gz   All calls in VCF format with annotations, for IGV or
  <sample>.annotated.vcf.gz.tbi  other genomics tools (keep the .tbi index next to it)

No matched normal tissue was sequenced, so somatic (tumor) and inherited (germline)
variants cannot be fully told apart. Variants DRAGEN matched to population
databases are already removed. A variant allele fraction (VAF) near 0.5 or 1.0
suggests an inherited variant.
