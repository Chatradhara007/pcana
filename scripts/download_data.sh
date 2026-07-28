#!/usr/bin/env bash
# Fetch everything steps 3-5 need. ~5 GB, ~15 min on a fast link.
#
#   ./scripts/download_data.sh            # chr20 (default)
#   CHROM=chr21 ./scripts/download_data.sh
#
# Only public HTTPS is used -- no AWS credentials, no aspera, no login.
# Requires: curl, python3 with pysam (pip install -r requirements.txt).
#
# Why these three sources:
#   reads   ONT Open Data, HG002 R10.4.1 kit14 dorado SUP 60x, aligned to
#           GRCh38_no_alt_analysis_set with minimap2. Sliced to one chromosome
#           over the network via the BAM index -- the full file is 205 GB.
#   truth   GIAB v4.2.1 small-variant benchmark for HG002, plus the
#           high-confidence BED. Table III is uninterpretable without the BED
#           (see GUIDE.md, "The one thing that will silently ruin your results").
#   ref     GRCh38. Only the requested chromosome is pulled, by byte range off
#           the .fai. The script verifies its MD5 against the M5 tag in the
#           BAM header, so a reference/BAM mismatch fails here instead of
#           silently producing garbage loci.
set -euo pipefail
cd "$(dirname "$0")/.."

CHROM=${CHROM:-chr20}
DATA=${DATA:-data}
BAM_URL=${BAM_URL:-https://ont-open-data.s3.amazonaws.com/giab_2023.05/analysis/variant_calling/hg002_sup_60x/hg002.haplotagged.bam}
GIAB=https://s3.amazonaws.com/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38
REF_URL=https://s3.amazonaws.com/1000genomes/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa

mkdir -p "$DATA"

fetch() {  # fetch <url> <dest>
    [ -s "$2" ] && { echo "have $2"; return; }
    echo "fetching $(basename "$2")"
    curl -fsS --retry 4 --retry-delay 2 -o "$2.part" "$1"
    mv "$2.part" "$2"
}

echo "=== 1/3  GIAB v4.2.1 truth set ==="
fetch "$GIAB/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"     "$DATA/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
fetch "$GIAB/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi" "$DATA/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi"
fetch "$GIAB/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
      "$DATA/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"

echo
echo "=== 2/3  GRCh38 $CHROM (byte-range off the .fai, not the whole 3 GB) ==="
fetch "$REF_URL.fai" "$DATA/GRCh38.full.fa.fai"
REF="$DATA/GRCh38.$CHROM.fa"
if [ ! -s "$REF" ]; then
    read -r N OFF LB LW < <(awk -v c="$CHROM" '$1==c {print $2, $3, $4, $5}' "$DATA/GRCh38.full.fa.fai")
    [ -n "${N:-}" ] || { echo "no such contig in the reference: $CHROM" >&2; exit 1; }
    REM=$(( N % LB ))
    BYTES=$(( (N / LB) * LW + (REM > 0 ? REM + 1 : 0) ))
    printf '>%s\n' "$CHROM" > "$REF.part"
    curl -fsS --retry 4 --retry-delay 2 -r "$OFF-$(( OFF + BYTES - 1 ))" "$REF_URL" >> "$REF.part"
    mv "$REF.part" "$REF"
fi
python3 -c "import pysam,sys; pysam.faidx(sys.argv[1])" "$REF"

echo
echo "=== 3/3  HG002 reads, $CHROM slice (streamed over the BAM index) ==="
BAM="$DATA/hg002.$CHROM.bam"
if [ ! -s "$BAM" ]; then
    python3 - "$BAM_URL" "$BAM" "$CHROM" <<'PY'
import sys, time, pysam
url, out, chrom = sys.argv[1:4]
t0 = time.time()
src = pysam.AlignmentFile(url)
dst = pysam.AlignmentFile(out + ".part", "wb", template=src)
n = 0
for aln in src.fetch(chrom):
    dst.write(aln)
    n += 1
    if n % 50000 == 0:
        print(f"  {n} reads  {time.time()-t0:.0f}s", flush=True)
dst.close(); src.close()
import os; os.replace(out + ".part", out)
print(f"  {n} reads in {time.time()-t0:.0f}s", flush=True)
PY
fi
[ -s "$BAM.bai" ] || python3 -c "import pysam,sys; pysam.index(sys.argv[1])" "$BAM"

echo
echo "=== verifying the reference matches the alignment reference ==="
python3 - "$REF" "$BAM" "$CHROM" <<'PY'
import sys, hashlib, pysam
ref, bam, chrom = sys.argv[1:4]
got = hashlib.md5(pysam.FastaFile(ref).fetch(chrom).upper().encode()).hexdigest()
m5 = next((d.get("M5") for d in pysam.AlignmentFile(bam).header.get("SQ", [])
           if d["SN"] == chrom), None)
if m5 is None:
    print(f"  BAM header has no M5 for {chrom}; skipping check (md5={got})")
elif m5 != got:
    sys.exit(f"  MISMATCH: reference {chrom} md5={got} but BAM was aligned to {m5}")
else:
    print(f"  OK  {chrom} md5={got} matches the BAM header M5")
PY

echo
echo "Done. Now:"
echo "  make extract REF=$DATA/GRCh38.$CHROM.fa BAM=$DATA/hg002.$CHROM.bam \\"
echo "               VCF=$DATA/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \\"
echo "               BED=$DATA/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed CHROM=$CHROM"
echo "  make analyze CHROM=$CHROM"
echo "  make ablation CHROM=$CHROM"
echo "  make figures"
