# Single-Cell Multiomics

Reusable Python workflow for sample-aware RNA count aggregation and exploratory comparison of paired RNA and ATAC sample-level representations.

![Synthetic demonstration preview](results/synthetic_demo/preview.png)

## Research context

This independently implemented portfolio example is motivated by the methods used in the [EBV Foundation Model Atlas](https://github.com/Thangameeran/EBV-foundation-model-atlas), a separate manuscript-associated research resource. This repository does not reproduce its findings, contain its original analysis code or redistribute its data. All bundled count tables and the preview are **synthetic**; they are not biological evidence.

## Quick start

Python 3.10 or newer is recommended.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python src/multiomics.py \
  --rna examples/synthetic_rna.csv \
  --metadata examples/synthetic_metadata.csv \
  --atac examples/synthetic_atac.csv \
  --out results/synthetic_demo --synthetic
```

## Input contracts

- RNA CSV: one row per cell, first identifier column `cell_id`, remaining columns nonnegative integer counts for features.
- Metadata CSV: `cell_id`, `sample_id`, `group`; exactly one matching row per RNA cell. Each sample must have a consistent group label.
- ATAC CSV: one row per biological sample, `sample_id`, remaining columns nonnegative integer peak counts, obtained independently from appropriately quality-controlled and harmonized data. Sample IDs must match RNA pseudobulk samples exactly.

Use appropriately filtered input tables and comparable biological samples. The example pools cells within each sample; for cell-type-specific analysis, run on preselected cell types with appropriate sample-level coverage. No raw-read processing or peak calling is performed.

## Outputs

- Cell-level count and detected-feature summaries
- Sample-level pseudobulk counts and log-CPM matrices
- RNA PCA coordinates and variance explained
- Paired RNA and ATAC sample-distance vectors and descriptive Spearman correlation
- Three-panel exploratory preview

See [methods and limitations](docs/METHODS.md) and [test coverage](tests/test_multiomics.py).

## Attribution

Research context: Shaik Ismail Mohammed Thangameeran, PhD — [research profile](https://github.com/Thangameeran). The standalone demonstration code was newly prepared with AI assistance. No software license has yet been specified.
