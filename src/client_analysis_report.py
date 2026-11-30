#!/usr/bin/env python3
"""Client-facing analysis report (Markdown) for the tumor-only handoff folder.

Describes what was done, with software, reference and annotation versions,
per-sample sequencing QC, the variant filtering funnel and the delivered
files. Run by rule client_report (Snakemake `script:`); pandoc renders the PDF.
"""

import csv
import datetime
import gzip
import json
import os
import re
import subprocess

sm = snakemake  # noqa: F821  (injected by Snakemake)
cfg = sm.config
SAMPLES = sm.params.samples
CALIB = sm.params.calib
CALLS = sm.params.calls_dir  # .../<calib>/{sample}
TAG_NAMES = {
    "GenomeAssembly": "assembly",
    "gnomad": "gnomAD genomes",
    "gnomad-exome": "gnomAD exomes",
    "oneKg": "1000 Genomes",
    "cosmic": "COSMIC",
    "clinvar": "ClinVar",
}


def metrics(path, section=None):
    """DRAGEN metrics CSV -> {metric name: (value, pct)}."""
    out = {}
    with open(path) as fh:
        for row in csv.reader(fh):
            if len(row) < 4 or (section and row[0] != section) or row[1]:
                continue
            out[row[2]] = (row[3], row[4] if len(row) > 4 else "")
    return out


def kv_yaml(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            k, _, v = line.partition(":")
            d[k.strip()] = v.strip().strip('"')
    return d


def first_line(cmd, pattern=r"[0-9]+(\.[0-9]+)+"):
    try:
        out = subprocess.run(
            cmd, shell=True, capture_output=True, text=True, timeout=60
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return "NA"
    m = re.search(pattern, out)
    return m.group(0) if m else "NA"


def count_records(vcf, flt=""):
    out = subprocess.run(
        f"bcftools view -H {flt} {vcf} | wc -l",
        shell=True, capture_output=True, text=True, check=True,
    ).stdout
    return int(out.strip())


def csv_rows(path):
    with open(path) as fh:
        return sum(1 for _ in fh) - 1


def fmt_int(x):
    return f"{int(float(x)):,}"


def nirvana_sources(json_gz):
    with gzip.open(json_gz, "rt") as fh:
        head = fh.read(200_000)
    head = head[: head.index('"positions"')].rstrip(",") + "}"
    h = json.loads(head)["header"]
    src = {}
    for d in h["dataSources"]:
        # keep the newest version when a source is listed twice (dbSNP)
        src.setdefault(d["name"], d)
    return h["annotator"].split("+")[0].split("-")[0].split()[-1], src


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + ":---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


# ---- collect ------------------------------------------------------------
versions = kv_yaml(sm.input.versions)
with open(sm.input.versions) as fh:
    # dragen: "<build>\n<x.y.z>" (multi-line); the last x.y.z is the release
    _dv = re.findall(r"\b\d+\.\d+\.\d+\b", fh.read().split("ica:")[0])
dragen_ver = _dv[-1] if _dv else cfg["dragen_version"]
ica_ver, src = nirvana_sources(sm.input.json)

tag_db = {}
if os.path.exists(sm.params.tag_db_json):
    with open(sm.params.tag_db_json) as fh:
        tag_db = {
            TAG_NAMES.get(k, k): next(iter(v.values())).replace("_trimmed", "")
            for k, v in json.load(fh).items()
        }

qc, funnel, sp = [], [], {}
for s in SAMPLES:
    d = CALLS.format(sample=s)
    mm = metrics(os.path.join(d, f"{s}.mapping_metrics.csv"), "MAPPING/ALIGNING SUMMARY")
    cov = metrics(os.path.join(d, f"{s}.wgs_coverage_metrics.csv"), "COVERAGE SUMMARY")
    plo = metrics(os.path.join(d, f"{s}.ploidy_estimation_metrics.csv"))
    cnv = metrics(os.path.join(d, f"{s}.cnv_metrics.csv"), "CNV SUMMARY")
    tmb = metrics(os.path.join(d, f"{s}.tmb.metrics.csv"))
    sp[s] = kv_yaml(os.path.join(d, f"{s}.somatic_params.yaml"))
    reads = float(mm["Total input reads"][0])
    read_len = float(mm["Total bases"][0]) / reads
    qc.append([
        s,
        f"{reads / 1e6:,.0f} M",
        f"{read_len:.0f} bp",
        f"{float(mm['Mapped reads'][1]):.1f}%",
        f"{float(mm['Number of duplicate marked reads'][1]):.1f}%",
        f"{float(cov['Median autosomal coverage over genome'][0]):.0f}x",
        f"{float(cov['PCT of genome with coverage [  20x: inf)'][0]):.0f}%",
        plo.get("Ploidy estimation", ("NA",))[0],
        tmb.get("TMB", ("NA",))[0],
    ])
    vcf = os.path.join(d, f"{s}.hard-filtered.vcf.gz")
    client = os.path.join(sm.params.client_dir, s, s)
    funnel.append([
        s,
        fmt_int(count_records(vcf)),
        fmt_int(count_records(vcf, "-f PASS")),
        fmt_int(count_records(os.path.join(sm.params.cand_dir, f"{s}.raw.vcf.gz"))),
        fmt_int(csv_rows(client + ".all_variants.csv")),
        fmt_int(csv_rows(client + ".candidates.csv")),
    ])
    sp[s]["cnv_pass"] = (
        int(cnv.get("Number of passing amplifications", ("0",))[0])
        + int(cnv.get("Number of passing deletions", ("0",))[0])
    )

tools = [
    ["Illumina DRAGEN", dragen_ver, "Trimming, alignment, duplicate marking, somatic SNV/indel, CNV, SV, TMB"],
    ["Illumina Connected Annotations (Nirvana)", ica_ver, "Variant annotation"],
    ["bcftools / htslib", first_line("bcftools --version"), "VCF filtering, merging, indexing"],
    ["Snakemake", first_line("snakemake --version"), "Workflow manager"],
    ["Python", first_line("python3 --version"), "Tables and reports"],
    ["MultiQC", first_line("multiqc --version"), "QC aggregation"],
    ["pandoc / typst", f"{first_line('pandoc --version')} / {first_line('typst --version')}", "PDF rendering"],
]


def s_ver(name):
    d = src.get(name)
    return f"{d['version']} ({d['releaseDate']})" if d else "NA"


ref_name = os.path.basename(cfg["somatic_reference"].rstrip("/"))
_rv = re.search(r"-r(\d+\.\d+-\d+)$", ref_name)
ref_rel = f" release {_rv.group(1)}" if _rv else ""
refs = [
    ["Reference genome", f"GRCh38 / hg38, Illumina DRAGEN prebuilt hg38 alt-masked{ref_rel} (linear; CNV- and HLA-enabled), hash table v{versions.get('hashtable_version', '11')}"],
    ["SNV systematic-noise baseline", f"`{os.path.basename(cfg['vc_systematic_noise'])}`"],
    ["SV systematic-noise baseline", f"`{os.path.basename(cfg['sv_systematic_noise'])}`"],
    ["CNV population B-allele sites", f"`{os.path.basename(cfg['cnv_population_baf_vcf'])}`"],
    ["DRAGEN germline tagging database", ", ".join(f"{k} {v}" for k, v in tag_db.items()) or "NA"],
    ["Gene models (annotation)", f"Ensembl {s_ver('Ensembl')}; RefSeq {s_ver('RefSeq')}"],
    ["Population frequencies", f"gnomAD {s_ver('gnomAD')}; 1000 Genomes {s_ver('1000 Genomes Project')}"],
    ["Clinical / cancer databases", f"ClinVar {s_ver('ClinVar')}; COSMIC {s_ver('COSMIC')}"],
    ["Variant identifiers", f"dbSNP {s_ver('dbSNP')}"],
    ["Pathogenicity / conservation", f"REVEL {s_ver('REVEL')}; phyloP {s_ver('phyloP')}"],
    ["Gene panel coordinates", f"GENCODE `{os.path.basename(cfg['gene_gtf'])}`"],
]

cov_txt = ", ".join(f"{s} {float(sp[s]['median_cov']):.0f}x" for s in SAMPLES)
thr_txt = ", ".join(f"{s} {sp[s]['callability_thresh']}" for s in SAMPLES)
bin_txt = ", ".join(f"{s} {int(sp[s]['cnv_interval_width']) // 1000} kb" for s in SAMPLES)
n_genes = sm.params.n_panel_genes

params_tbl = [
    ["Analysis mode", "DRAGEN somatic tumor-only (no matched normal)"],
    ["Adapter / quality trimming", f"TruSeq adapters, minimum base quality {cfg['trim_min_quality']}, minimum read length {cfg['trim_min_length']}"],
    ["Target variant allele fraction", f"{float(cfg['vc_target_vaf']):.0%}"],
    ["Minimum depth for a callable position", f"{thr_txt} reads ({cfg['callability_fraction']} x median coverage; DRAGEN default 50)"],
    ["COSMIC hotspot positions", "never tagged as germline"],
    ["CNV calling", f"self-normalized, bin width {bin_txt}"],
    ["Rare-variant cutoff (Candidates)", "gnomAD allele frequency < 0.1%"],
]

_nv = re.search(r"v\d+(\.\d+)*", os.path.basename(cfg["vc_systematic_noise"]))
noise_ver = _nv.group(0) if _nv else "Illumina"
today = datetime.date.today().isoformat()
samples_txt = ", ".join(SAMPLES)

# ---- write --------------------------------------------------------------
md = f"""---
title: "Whole-genome sequencing analysis report"
subtitle: "Somatic variant calling in organoids {samples_txt}"
date: "{today}"
header-includes: |
  ```{{=typst}}
  #show table: set par(justify: false)
  ```
---

## Overview

Whole-genome sequencing (WGS) data from {len(SAMPLES)} endometrial cancer organoid
samples ({samples_txt}) were analysed to identify DNA variants, with a focus on
oncogenes and tumor suppressors of the PI3K and RAS/MAPK pathways. No matched
normal (non-tumor) tissue was available, so the analysis used Illumina DRAGEN
in **tumor-only mode**: variants are called from the organoid DNA alone and
likely inherited variants are removed using population databases.

The main results are in `pi3k_rasmapk_summary.pdf`. This report describes how
they were produced and lists every software and database version used.

## Sequencing quality

{md_table(
    ["Sample", "Reads", "Read length", "Mapped", "Duplicates",
     "Median coverage", "Genome ≥ 20x", "Sex chromosomes", "TMB (mut/Mb)*"],
    qc,
)}

Median coverage was {cov_txt}: each genome position was read about that many
times. This is standard for germline WGS but low for tumor analysis: variants present in fewer
than ~15% of the DNA copies may be missed.

\\* Tumor mutational burden as estimated by DRAGEN. Without a matched normal,
rare inherited variants inflate this number; treat it as approximate.

## Analysis steps

1. **Read trimming and alignment.** Adapters and low-quality bases were trimmed,
   reads were aligned to the human reference genome (GRCh38) and PCR/optical
   duplicates were marked (DRAGEN {dragen_ver}).
2. **Variant calling.** Small variants (single-nucleotide variants and short
   insertions/deletions), copy-number changes (CNV) and structural variants (SV)
   were called with the DRAGEN tumor-only somatic pipeline. Illumina's
   systematic-noise baselines removed recurrent sequencing artefacts.
3. **Coverage-adapted settings.** DRAGEN's defaults assume ~100x tumor
   coverage. Because these samples have ~25x, the minimum depth for a callable
   position and the CNV bin size were scaled to each sample's median coverage
   (see Parameters).
4. **Germline tagging.** Variants seen in population databases (gnomAD,
   1000 Genomes) were tagged as likely inherited (`Germline_DB`) and removed
   from the delivered files. COSMIC cancer hotspot positions were exempt.
5. **Annotation.** The remaining variants were annotated with Illumina
   Connected Annotations {ica_ver}: affected gene and transcript, effect on the
   protein, population frequency (gnomAD), clinical significance (ClinVar),
   pathogenicity score (REVEL) and conservation (phyloP).
6. **Gene panel.** Variants in {n_genes} genes of the PI3K and RAS/MAPK pathways,
   upstream receptor tyrosine kinases and endometrial cancer subtype genes were
   reviewed in detail (`pi3k_rasmapk_summary.pdf`).
7. **Genome-wide candidates.** Across all genes, variants that passed all
   filters, change the protein sequence and are rare in the population
   (gnomAD < 0.1%) are listed in the Candidates table of each sample.

## Variant filtering

{md_table(
    ["Sample", "All DRAGEN calls", "Passed quality filters",
     "Not in population DB", "Delivered (chr1-22, X, Y, M)", "Candidates"],
    funnel,
)}

*Delivered* = rows in `<sample>.all_variants.csv` and records in
`<sample>.annotated.vcf.gz`. Calls on unplaced, decoy and HLA sequences were
left out because they cannot be annotated. *Candidates* = rare protein-altering
variants (`<sample>.candidates.csv`).

Copy number: passing copy-number events per sample:
{", ".join(f"{s} {sp[s]['cnv_pass']}" for s in SAMPLES)}. Tumor purity
could not be estimated. CNV and SV calls are not part of the delivered files
and are available on request.

## Parameters

{md_table(["Setting", "Value"], params_tbl)}

## Software

{md_table(["Software", "Version", "Used for"], tools)}

## Reference genome and databases

{md_table(["Resource", "Version"], refs)}

## Limitations

- **No matched normal.** Somatic (tumor-acquired) status is inferred, not
  proven. A rare inherited variant can look like a somatic one, especially at a
  variant allele fraction (VAF) near 50% or 100%.
- **Coverage ~25x.** Variants in a minority of cells (VAF below ~15%) are
  supported by very few reads and may be missed or filtered.
- **Organoid culture.** Organoids can gain or lose variants during culture
  compared with the original tumor.
- **Databases.** ClinVar classifications describe inherited disease risk, not
  tumor relevance. Population databases under-represent some ancestries.

## Delivered files

| File | Content |
|:---|:---|
| `README.txt` | Guide to all files |
| `analysis_report.pdf` | This report |
| `pi3k_rasmapk_summary.pdf` / `.xlsx` | PI3K / RAS-MAPK results per sample |
| `<sample>/<sample>.variants.xlsx` | Excel workbook: README, Candidates, All variants |
| `<sample>/<sample>.candidates.csv` | Rare protein-altering variants |
| `<sample>/<sample>.all_variants.csv` | All delivered variants, one row each |
| `<sample>/<sample>.annotated.vcf.gz` (+ `.tbi`) | Same variants in VCF format (for IGV and other tools) |

## Suggested methods text

Whole-genome sequencing data from organoids {samples_txt} (median autosomal
coverage {cov_txt}) were analysed with Illumina DRAGEN {dragen_ver} in somatic
tumor-only mode, as no matched normal tissue was available. Reads were adapter-
and quality-trimmed, aligned to GRCh38 (DRAGEN alt-masked linear reference,
hash table v{versions.get('hashtable_version', '11')}) and duplicate-marked. Small
variants were called with the DRAGEN somatic caller using Illumina's WGS
systematic-noise baseline ({noise_ver}); variants present in gnomAD or 1000 Genomes
were tagged as germline, with COSMIC hotspot positions exempt. The minimum depth
for a callable position was set to half the median coverage ({thr_txt} reads).
Copy number was called with self-normalization ({bin_txt} bins). Variants were
annotated with Illumina Connected Annotations {ica_ver} (Ensembl
{src.get('Ensembl', {}).get('version', 'NA')}, gnomAD
{src.get('gnomAD', {}).get('version', 'NA')}, ClinVar
{src.get('ClinVar', {}).get('version', 'NA')}, REVEL). Candidate variants were
those that passed all DRAGEN filters, were not tagged germline by population
databases, had high or moderate predicted impact and a gnomAD allele frequency
below 0.1%.
"""

with open(sm.output.md, "w") as fh:
    fh.write(md)
with open(sm.log[0], "w") as log:
    subprocess.run(
        [
            "pandoc", sm.output.md, "-o", sm.output.pdf, "--pdf-engine=typst",
            "-V", "fontsize=10pt", "-V", "margin-x=1.8cm", "-V", "margin-y=1.8cm",
        ],
        stderr=log, check=True,
    )
