#!/usr/bin/env python3
"""Per-sample client bundle: one annotated VCF plus Excel / CSV tables.

The VCF is the Nirvana CSQ VCF of the tumor-only candidate calls (PASS, not
tagged Germline_DB) with the site-level Nirvana JSON annotations (dbSNP,
gnomAD, ClinVar, REVEL, phyloP) added as INFO fields and rsIDs in ID.

Usage: client_bundle.py SAMPLE CSQ_VCF ANNOT_TSV CANDIDATES_TSV OUT_PREFIX
  writes OUT_PREFIX.annotated.vcf (bgzip + index done by the caller),
  OUT_PREFIX.variants.xlsx, OUT_PREFIX.all_variants.csv,
  OUT_PREFIX.candidates.csv
"""

import csv
import gzip
import re
import sys

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill

ANNOT_COLS = [
    "variant_id", "rsid", "gnomad_af", "gnomad_hom", "clinvar", "clinvar_review",
    "clinvar_conditions", "revel", "phylop",
]
NEW_INFO = [
    # (INFO id, annotation column, Number, Type, description)
    ("gnomAD_AF", "gnomad_af", "1", "Float", "gnomAD allele frequency, all populations"),
    ("gnomAD_HomCount", "gnomad_hom", "1", "Integer", "gnomAD homozygous individual count"),
    ("ClinVar", "clinvar", ".", "String", "ClinVar germline classification(s), '|'-separated"),
    ("ClinVar_Review", "clinvar_review", ".", "String", "ClinVar review status, '|'-separated"),
    ("ClinVar_Conditions", "clinvar_conditions", ".", "String", "ClinVar conditions, '|'-separated, spaces as '_'"),
    ("REVEL", "revel", "1", "Float", "REVEL missense pathogenicity score (0-1, higher = more damaging)"),
    ("phyloP", "phylop", "1", "Float", "phyloP conservation score (higher = more conserved)"),
]
CSQ_FIELDS = [
    "allele", "consequence", "gene", "feature_type", "feature", "canonical",
    "hgvsg", "hgvsc", "hgvsp", "variant_id", "impact", "gene_ncbi_id",
    "complete_overlap", "biotype",
]
PRIMARY = re.compile(r"^chr([0-9]+|X|Y|M)$")
IMPACT_RANK = {"high": 0, "moderate": 1, "low": 2, "modifier": 3}

ALL_COLS = [
    ("chrom", "Chromosome"),
    ("pos", "Position (hg38)"),
    ("ref", "Reference allele"),
    ("alt", "Variant allele"),
    ("gene", "Gene"),
    ("consequence", "Effect on gene (Sequence Ontology term)"),
    ("impact", "Impact class: high / moderate / low / modifier"),
    ("hgvsc", "cDNA change (canonical transcript)"),
    ("hgvsp", "Protein change (canonical transcript)"),
    ("vaf", "Variant allele fraction: share of reads carrying the variant"),
    ("alt_reads", "Reads carrying the variant"),
    ("depth", "Total reads at the position"),
    ("germline_status", "DRAGEN somatic/germline tag"),
    ("rsid", "dbSNP ID"),
    ("gnomad_af", "Population frequency in gnomAD (blank = not seen)"),
    ("clinvar", "ClinVar classification"),
    ("clinvar_conditions", "ClinVar conditions"),
    ("revel", "REVEL score (missense only, 0-1, >0.5 suggests damaging)"),
    ("phylop", "phyloP conservation (higher = more conserved)"),
    ("cytoband", "Cytoband"),
]
HEADER_FILL = PatternFill("solid", fgColor="DDDDDD")


def vcf_escape(s):
    return (
        s.replace(";", "|")
        .replace(" ", "_")
        .replace(",", "%2C")
        .replace("=", "%3D")
    )


def vid(chrom, pos, ref, alt):
    c = chrom.removeprefix("chr")
    return f"{'MT' if c == 'M' else c}-{pos}-{ref}-{alt}"


def read_annotations(path):
    with open(path) as fh:
        return {
            r[0]: dict(zip(ANNOT_COLS, r))
            for r in csv.reader(fh, delimiter="\t")
        }


def parse_info(info):
    d = {}
    for kv in info.split(";"):
        k, _, v = kv.partition("=")
        d[k] = v
    return d


def best_csq(csq):
    """Canonical transcript with the most severe impact, else most severe any."""
    if not csq:
        return {}
    recs = [dict(zip(CSQ_FIELDS, x.split("|"))) for x in csq.split(",")]
    recs = [r for r in recs if r.get("feature_type") == "Transcript"] or recs
    return min(
        recs,
        key=lambda r: (
            r.get("canonical") != "True",
            IMPACT_RANK.get(r.get("impact"), 9),
        ),
    )


def strip_tx(h):
    return h.split(":", 1)[1] if ":" in h else h


def process_vcf(sample, csq_vcf, annots, out_vcf):
    rows = []
    with gzip.open(csq_vcf, "rt") as fin, open(out_vcf, "w") as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
                continue
            if line.startswith("#CHROM"):
                for iid, _, n, t, desc in NEW_INFO:
                    fout.write(
                        f'##INFO=<ID={iid},Number={n},Type={t},'
                        f'Description="{desc} (Nirvana / Illumina Connected Annotations)">\n'
                    )
                fout.write(
                    f"##client_note=Sample {sample}: DRAGEN tumor-only PASS calls "
                    "not tagged Germline_DB, annotated with Nirvana\n"
                )
                fout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if not PRIMARY.match(f[0]):
                continue  # decoy / HLA / unplaced contigs: not annotated
            chrom, pos, _id, ref, alt, _q, filt, info = f[:8]
            a = annots.get(vid(chrom, pos, ref, alt), {})
            add = [
                f"{iid}={vcf_escape(a[col])}"
                for iid, col, *_ in NEW_INFO
                if a.get(col)
            ]
            if add:
                f[7] = info + ";" + ";".join(add)
            if a.get("rsid") and _id == ".":
                f[2] = a["rsid"].replace(",", ";")
            fout.write("\t".join(f) + "\n")

            inf = parse_info(info)
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            ad = fmt.get("AD", "").split(",")
            c = best_csq(inf.get("CSQ", ""))
            rows.append(
                {
                    "chrom": chrom,
                    "pos": int(pos),
                    "ref": ref,
                    "alt": alt,
                    "gene": c.get("gene", ""),
                    "consequence": c.get("consequence", "intergenic_variant").replace("&", ", "),
                    "impact": c.get("impact", "modifier"),
                    "hgvsc": strip_tx(c.get("hgvsc", "")),
                    "hgvsp": strip_tx(c.get("hgvsp", "")),
                    "vaf": num(fmt.get("AF")),
                    "alt_reads": num(ad[1]) if len(ad) > 1 else None,
                    "depth": num(fmt.get("DP")),
                    "germline_status": inf.get("GermlineStatus", ""),
                    "rsid": a.get("rsid", ""),
                    "gnomad_af": num(a.get("gnomad_af")),
                    "clinvar": a.get("clinvar", ""),
                    "clinvar_conditions": a.get("clinvar_conditions", ""),
                    "revel": num(a.get("revel")),
                    "phylop": num(a.get("phylop")),
                    "cytoband": inf.get("CTB", ""),
                }
            )
    return rows


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return int(v) if v.is_integer() else v


def write_sheet(ws, header, rows):
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True)
        c.fill = HEADER_FILL
    for r in rows:
        ws.append(r)
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for col in ws.iter_cols(min_row=1, max_row=min(ws.max_row, 200)):
        w = max(len(str(c.value or "")) for c in col)
        ws.column_dimensions[col[0].column_letter].width = min(max(w + 2, 8), 40)


def readme(sample, n_all, n_cand):
    return [
        f"Sample {sample}: somatic variant calls (tumor-only whole-genome sequencing)",
        "",
        "Sheets",
        f"  Candidates ({n_cand} rows): START HERE. Rare (gnomAD < 0.1%) protein-altering "
        "variants; panel genes (PI3K / RAS-MAPK) flagged in panel_category.",
        f"  All variants ({n_all} rows): every high-quality (PASS) call on chr1-22/X/Y/M that "
        "DRAGEN did not tag as a known population variant, one row per variant, annotated on the canonical transcript.",
        "",
        "How to read it",
        "  - No matched normal tissue was sequenced, so somatic (tumor) and inherited "
        "(germline) variants cannot be fully separated. GermlineStatus is DRAGEN's best guess "
        "from population databases.",
        "  - VAF near 0.5 or 1.0 often means an inherited (germline) variant; lower VAF fits a "
        "somatic variant present in part of the cells.",
        "  - Impact: high = likely breaks the protein (stop, frameshift, splice site); "
        "moderate = changes an amino acid; low / modifier = unlikely to change the protein.",
        "  - ClinVar classifications describe inherited disease, not tumor relevance.",
        "  - Use the filter arrows in the header row to sort and filter (e.g. by gene).",
        "",
        "Columns (All variants)",
        *[f"  {k}: {d}" for k, d in ALL_COLS],
        "",
        "Files",
        f"  {sample}.annotated.vcf.gz: same calls in VCF format for IGV or other tools. "
        "Per-transcript annotations in INFO/CSQ; gnomAD, ClinVar, REVEL, phyloP in INFO.",
        f"  {sample}.all_variants.csv / {sample}.candidates.csv: same tables as plain CSV.",
        "",
        "Reference genome: GRCh38 (hg38). Caller: Illumina DRAGEN 4.4.7 tumor-only. "
        "Annotation: Illumina Connected Annotations (Nirvana).",
    ]


def main():
    sample, csq_vcf, annot_tsv, cand_tsv, prefix = sys.argv[1:6]
    rows = process_vcf(sample, csq_vcf, read_annotations(annot_tsv), prefix + ".annotated.vcf")

    with open(cand_tsv) as fh:
        reader = csv.reader(fh, delimiter="\t")
        cand_header = next(reader)
        cand = [r for r in reader if r[0] == sample]
    cand = [[num(v) if num(v) is not None else v for v in r] for r in cand]

    keys = [k for k, _ in ALL_COLS]
    all_rows = [[r[k] for k in keys] for r in rows]

    with open(prefix + ".all_variants.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        w.writerows(all_rows)
    with open(prefix + ".candidates.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cand_header)
        w.writerows(cand)

    wb = Workbook()
    ws = wb.active
    ws.title = "README"
    for line in readme(sample, len(all_rows), len(cand)):
        ws.append([line])
    ws["A1"].font = Font(bold=True, size=13)
    ws.column_dimensions["A"].width = 120
    write_sheet(wb.create_sheet("Candidates"), cand_header, cand)
    write_sheet(wb.create_sheet("All variants"), keys, all_rows)
    wb.save(prefix + ".variants.xlsx")


if __name__ == "__main__":
    main()
