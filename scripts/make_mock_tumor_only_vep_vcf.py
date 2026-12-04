#!/usr/bin/env python3
"""
make_mock_tumor_only_vep_vcf.py
-----------------------------------------------------------------------------
Builds a small VEP-annotated Mutect2 tumor-only VCF for the nf-autoseq
CLASSIFY_TUMOR_ONLY_VARIANTS nf-test.

Why synthetic:
  - No public tumor-only Mutect2 VCF with VEP CSQ (gnomADg_AF) exists in
    nf-core/test-datasets (modules, sarek).
  - Records must cover every FILTER / gnomADg_AF rule of the classifier.

Header:
  - Mutect2 FILTER lines + VEP 115 CSQ line copied from the
    TUMOR_NORMAL-all.somatic.vep.vcf.gz fixture (SAGE lines dropped).
  - Contigs from the truncated GRCh37 test genome; single TUMOR sample.

Records (contig 1, REF from the test genome), expected with threshold 0.01:
  100000  PASS                       gnomADg_AF=0.25   -> likely_germline (gnomad_af)
  105000  PASS                       gnomADg_AF=0.001  -> somatic
  110000  PASS                       gnomADg_AF=       -> somatic (missing AF)
  115000  PASS                       gnomADg_AF=0.01   -> somatic (AF == threshold)
  120000  panel_of_normals           gnomADg_AF=       -> likely_germline (panel_of_normals)
  125000  germline                   gnomADg_AF=0.30   -> likely_germline (mutect2_germline, gnomad_af)
  130000  panel_of_normals;germline  gnomADg_AF=0.40   -> likely_germline (all three)
  135000  weak_evidence              gnomADg_AF=0      -> dropped
  140000  germline;strand_bias       gnomADg_AF=0.20   -> dropped (mixed tags)

Usage (from the test-datasets repo root):
  python3 scripts/make_mock_tumor_only_vep_vcf.py \
      testdata/vcf/TUMOR_NORMAL-all.somatic.vep.vcf.gz \
      reference/GRCh37/genome/human_g1k_v37_decoy.fasta \
      testdata/vcf/TUMOR_ONLY_mutect2_filtered.vep.vcf
  bgzip testdata/vcf/TUMOR_ONLY_mutect2_filtered.vep.vcf
  tabix -p vcf testdata/vcf/TUMOR_ONLY_mutect2_filtered.vep.vcf.gz
"""
import gzip
import re
import sys

hdr_vcf, fasta, out = sys.argv[1:4]

# Reference sequence for REF bases and contig lengths
seq = {}
name = None
for line in open(fasta):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        seq[name] = []
    else:
        seq[name].append(line)
seq = {k: "".join(v) for k, v in seq.items()}

# Header lines reused from the paired VEP fixture
KEEP_INFO = {"CSQ", "DP", "POPAF", "TLOD"}
KEEP_FORMAT = {"AD", "AF", "DP", "GT"}
mutect2_filter = re.compile(r"^##FILTER=<ID=([a-z_]+|PASS|FAIL),")
source = [l.rstrip("\n") for l in gzip.open(hdr_vcf, "rt") if l.startswith("##")]
filters = [l for l in source if mutect2_filter.match(l)]
infos = [l for l in source if l.startswith("##INFO=") and l.split("ID=")[1].split(",")[0] in KEEP_INFO]
formats = [l for l in source if l.startswith("##FORMAT=") and l.split("ID=")[1].split(",")[0] in KEEP_FORMAT]
vep = [l for l in source if l.startswith("##VEP=")]
csq_fields = next(l for l in infos if "ID=CSQ" in l).split("Format: ")[1].rstrip('">').split("|")

header = (
    ["##fileformat=VCFv4.2"]
    + filters
    + formats
    + infos
    + [f"##contig=<ID={c},length={len(s)}>" for c, s in seq.items()]
    + ["##source=FilterMutectCalls", "##source=Mutect2", "##tumor_sample=TUMOR"]
    + vep
    + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR"]
)

ALT = {"A": "G", "C": "T", "G": "A", "T": "C"}
RECORDS = [
    (100000, "PASS", "0.25"),
    (105000, "PASS", "0.001"),
    (110000, "PASS", ""),
    (115000, "PASS", "0.01"),
    (120000, "panel_of_normals", ""),
    (125000, "germline", "0.30"),
    (130000, "panel_of_normals;germline", "0.40"),
    (135000, "weak_evidence", "0"),
    (140000, "germline;strand_bias", "0.20"),
]


def csq(alt, af):
    values = dict.fromkeys(csq_fields, "")
    values.update(
        Allele=alt,
        Consequence="intergenic_variant",
        IMPACT="MODIFIER",
        ALLELE_NUM="1",
        VARIANT_CLASS="SNV",
        gnomADg_AF=af,
    )
    return "|".join(values[f] for f in csq_fields)


with open(out, "w") as fh:
    fh.write("\n".join(header) + "\n")
    for pos, filt, af in RECORDS:
        ref = seq["1"][pos - 1].upper()
        alt = ALT[ref]
        info = f"DP=100;POPAF=3.00;TLOD=25.00;CSQ={csq(alt, af)}"
        fh.write(f"1\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\tGT:AD:AF:DP\t0/1:60,40:0.400:100\n")
