#!/usr/bin/env python3
"""Sample-aware, exploratory RNA/ATAC analysis of count tables."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from scipy.stats import spearmanr


def read_counts(path, id_column):
    # Preserve identifiers exactly (including leading zeroes).
    frame = pd.read_csv(path, dtype={id_column: str}, keep_default_na=False)
    if id_column not in frame or frame.empty or len(frame.columns) < 2:
        raise ValueError(f'{path}: expected {id_column} and count columns')
    if frame[id_column].duplicated().any() or frame[id_column].str.strip().eq('').any():
        raise ValueError(f'{path}: missing or duplicate identifiers')
    counts = frame.set_index(id_column).apply(pd.to_numeric, errors='raise')
    values = counts.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError('Counts must be finite nonnegative integers')
    if (counts.sum(axis=1) <= 0).any():
        raise ValueError('Zero-library rows must be removed before analysis')
    return counts


def aggregate(counts, metadata):
    required = {'cell_id', 'sample_id', 'group'}
    if not required.issubset(metadata):
        raise ValueError('Metadata requires cell_id, sample_id, group')
    if metadata[list(required)].isna().any().any() or any(metadata[c].astype(str).str.strip().eq('').any() for c in required):
        raise ValueError('Missing metadata identifier or group')
    if metadata.cell_id.duplicated().any() or set(metadata.cell_id) != set(counts.index):
        raise ValueError('Metadata must match counts one-to-one')
    meta = metadata.set_index('cell_id').loc[counts.index]
    if (meta.groupby('sample_id').group.nunique() != 1).any():
        raise ValueError('Conflicting group labels within sample')
    sums = counts.groupby(meta.sample_id, sort=True).sum()
    sample_meta = meta.groupby('sample_id', sort=True).agg(group=('group', 'first'), n_cells=('group', 'size'))
    return sums, sample_meta


def log_cpm(counts):
    totals = counts.sum(axis=1)
    if (totals <= 0).any():
        raise ValueError('Zero library size')
    return np.log1p(counts.div(totals, axis=0) * 1e6)


def pca_scores(log_counts):
    if min(log_counts.shape) < 2:
        raise ValueError('PCA requires at least two samples and features')
    if not np.any(log_counts.var(axis=0) > 0):
        raise ValueError('PCA requires variable features')
    model = PCA(n_components=2, svd_solver='full')
    coords = pd.DataFrame(model.fit_transform(log_counts), index=log_counts.index, columns=['PC1', 'PC2'])
    return coords, model.explained_variance_ratio_


def paired_concordance(rna, atac):
    if set(rna.index) != set(atac.index):
        raise ValueError('RNA and ATAC sample IDs must match exactly')
    if len(rna) < 3:
        raise ValueError('At least three paired samples required')
    # Compare rank order of inter-sample distances; modalities need not share features.
    from scipy.spatial.distance import pdist
    ids = sorted(rna.index)
    a = pdist(rna.loc[ids].to_numpy(), metric='euclidean')
    b = pdist(atac.loc[ids].to_numpy(), metric='euclidean')
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        raise ValueError('Constant distance vector; correlation undefined')
    pairs = [(i, j) for k, i in enumerate(ids) for j in ids[k+1:]]
    table = pd.DataFrame(pairs, columns=['sample_a', 'sample_b'])
    table['rna_distance'] = a
    table['atac_distance'] = b
    return float(spearmanr(a, b).statistic), table


def run(rna_file, meta_file, atac_file, output, synthetic=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    rna = read_counts(rna_file, 'cell_id')
    meta = pd.read_csv(meta_file, dtype=str, keep_default_na=False)
    atac = read_counts(atac_file, 'sample_id')
    pb, sample_meta = aggregate(rna, meta)
    rn = log_cpm(pb)
    an = log_cpm(atac)
    scores, explained = pca_scores(rn)
    rho, pairs = paired_concordance(rn, an)
    qc = pd.DataFrame({'total_counts':rna.sum(axis=1), 'detected_features':(rna>0).sum(axis=1)})
    qc.to_csv(out/'cell_qc.csv', lineterminator='\n')
    pb.to_csv(out/'pseudobulk_counts.csv', lineterminator='\n')
    rn.to_csv(out/'rna_log_cpm.csv', lineterminator='\n')
    an.to_csv(out/'atac_log_cpm.csv', lineterminator='\n')
    sample_meta.join(scores).to_csv(out/'sample_pca.csv', lineterminator='\n')
    pairs.to_csv(out/'paired_distances.csv', index=False, lineterminator='\n')
    pd.DataFrame([{'n_cells':len(rna),'n_samples':len(pb),'distance_spearman_rho':rho,'pc1_variance':explained[0],'pc2_variance':explained[1]}]).to_csv(out/'summary.csv',index=False,lineterminator='\n')
    fig, axes = plt.subplots(1,3,figsize=(13,4))
    for group, rows in sample_meta.groupby('group'):
        v=scores.loc[rows.index]
        axes[0].scatter(v.PC1,v.PC2,label=group,s=48)
    axes[0].set(xlabel=f'PC1 ({explained[0]:.1%})',ylabel=f'PC2 ({explained[1]:.1%})',title='Sample-level RNA PCA')
    axes[0].legend(frameon=False)
    im=axes[1].imshow(rn.T,aspect='auto',cmap='viridis')
    axes[1].set(title='Pseudobulk RNA log-CPM',xlabel='Samples',ylabel='Features')
    fig.colorbar(im,ax=axes[1],fraction=.046)
    axes[2].scatter(pairs.rna_distance,pairs.atac_distance,s=25,alpha=.75)
    axes[2].set(xlabel='RNA distance',ylabel='ATAC distance',title=f'Paired geometry (ρ={rho:.2f})')
    fig.suptitle('Synthetic demonstration data' if synthetic else 'Exploratory sample-level analysis')
    fig.tight_layout()
    fig.savefig(out/'preview.png',dpi=160,bbox_inches='tight')
    plt.close(fig)
    print(f'Processed {len(rna)} cells and {len(pb)} paired samples; descriptive rho={rho:.4f}')


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rna',required=True)
    parser.add_argument('--metadata',required=True)
    parser.add_argument('--atac',required=True)
    parser.add_argument('--out',required=True)
    parser.add_argument('--synthetic',action='store_true',help='Label preview as synthetic')
    args=parser.parse_args()
    run(args.rna,args.metadata,args.atac,args.out,args.synthetic)
