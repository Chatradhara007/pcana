# PCANA Stage 2 -- run targets in order.
#
#   make setup      install dependencies
#   make validate   step 0  -- is the code correct?      (~1 min)
#   make demo       step 1  -- what does output look like? (~1 min)
#   make sweep      step 2  -- where can the method act?  (~2 min)
#   make figures    step 5  -- figures + LaTeX table
#
# Steps 3 and 4 need real data; see GUIDE.md for the download commands, then:
#   make extract REF=... BAM=... VCF=... BED=... CHROM=chr20
#   make analyze

PY       ?= python
CHROM    ?= chr20
CHROMS   ?= $(CHROM)
LOCI     ?= data/loci.$(CHROM).npz
TABLE    ?= results/table3.json
MODEL    ?= E2
SEED     ?= 0
WORKERS  ?= 4
MAX_PER_CLASS ?= 300
DEPTHS   ?= 5 10 15 20 30 40

.PHONY: setup validate demo sweep extract analyze ablation coverage figures test clean all

setup:
	$(PY) -m pip install -r requirements.txt

validate:
	$(PY) scripts/00_validate.py

demo:
	$(PY) scripts/01_demo_synthetic.py --n-loci 20 --depth 20 --vaf 0.35 \
		--require-call --json-out results/demo_table3.json

sweep:
	$(PY) scripts/02_regime_sweep.py --n-loci 6 --json-out results/regime.json

extract:
	@test -n "$(REF)" || (echo "set REF=/path/to/GRCh38.fa"; exit 1)
	@test -n "$(BAM)" || (echo "set BAM=/path/to/reads.bam"; exit 1)
	@test -n "$(VCF)" || (echo "set VCF=/path/to/truth.vcf.gz"; exit 1)
	@test -n "$(BED)" || (echo "set BED=/path/to/highconf.bed  -- REQUIRED, see GUIDE.md"; exit 1)
	$(PY) scripts/03_extract_loci.py --ref $(REF) --bam $(BAM) \
		--truth-vcf $(VCF) --mask-bed $(BED) --chroms $(CHROMS) \
		--max-per-class $(MAX_PER_CLASS) --seed $(SEED) --out $(LOCI)

analyze:
	$(PY) scripts/04_analyze_loci.py --loci $(LOCI) --model $(MODEL) \
		--require-call --max-per-class $(MAX_PER_CLASS) --seed $(SEED) \
		--workers $(WORKERS) --json-out $(TABLE)

# The E0/E1/E2 comparison IS falsification criterion 3. Run all three.
ablation:
	$(PY) scripts/04_analyze_loci.py --loci $(LOCI) --model E0 --require-call --max-per-class $(MAX_PER_CLASS) --seed $(SEED) --workers $(WORKERS) --json-out results/table3_E0.json
	$(PY) scripts/04_analyze_loci.py --loci $(LOCI) --model E1 --require-call --max-per-class $(MAX_PER_CLASS) --seed $(SEED) --workers $(WORKERS) --json-out results/table3_E1.json
	$(PY) scripts/04_analyze_loci.py --loci $(LOCI) --model E2 --require-call --max-per-class $(MAX_PER_CLASS) --seed $(SEED) --workers $(WORKERS) --json-out results/table3_E2.json

# Coverage-downsampling confirmatory sweep, one pre-specified primary model.
coverage:
	$(PY) scripts/06_coverage_sweep.py --loci $(LOCI) --model $(MODEL) \
		--depths $(DEPTHS) --max-per-class $(MAX_PER_CLASS) --seed $(SEED) \
		--workers $(WORKERS) --json-out results/coverage_sweep.json

figures:
	$(PY) scripts/05_make_figures.py --json $(TABLE) --outdir results

test:
	$(PY) -m pytest -q

all: validate demo sweep

clean:
	rm -rf results/*.json results/*.png results/*.tex
	find . -name __pycache__ -type d -exec rm -rf {} +
