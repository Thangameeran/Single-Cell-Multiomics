# Methods and limitations

1. Validate integer counts, unique identifiers, nonzero row totals and exact sample/cell alignment.
2. Report per-cell library size and number of detected features. This is a basic QC summary, not an automated filtering procedure; mitochondrial fractions, doublets, ambient RNA and batch effects require additional upstream handling.
3. Sum RNA counts within biological samples. Aggregation preserves count totals but can conceal composition differences; cell-type-specific pseudobulk may be needed.
4. Compute natural-log `log1p(count / library size * 1e6)` independently for each modality. This is exploratory normalization, not a replacement for assay-appropriate inferential methods or ATAC TF-IDF/LSI.
5. Compute centered PCA on sample-level RNA log-CPM features without feature scaling. PCA is descriptive and fitted to the full example; do not treat it as a held-out prediction benchmark.
6. Calculate Euclidean inter-sample distances in each normalized modality, align by sample ID, then compare upper-triangular distance vectors using Spearman rank correlation. No p-value is reported because distance pairs are dependent. This is a comparison of sample-level geometry, not a learned joint embedding or proof of biological association.

The synthetic data deliberately share a latent pattern across modalities; the high concordance is designed into the generator and is not a discovery. The demonstration is intended for small dense matrices, not a production-scale sparse single-cell pipeline. No differential expression, causal inference, donor adjustment, batch correction or clinical interpretation is provided.

Tests cover count aggregation and conservation, metadata mismatch, group consistency, log-CPM, PCA, sample reordering, unmatched modalities and invalid/zero counts. The generated example also exercises the full CLI and plotting workflow.
