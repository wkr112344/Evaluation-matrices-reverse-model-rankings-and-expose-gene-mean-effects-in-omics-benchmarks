"""Crossed bootstrap of an equally drug-weighted mean on an incomplete grid.
Each sampled occurrence of a drug is retained if it has sampled cells.
"""
import numpy as np

def draws(rng, drug, cell, n):
    nd, nc = drug.max()+1, cell.max()+1
    for _ in range(n):
        a = np.bincount(rng.integers(0, nd, nd), minlength=nd)
        b = np.bincount(rng.integers(0, nc, nc), minlength=nc)
        yield a, b[cell]

def drug_average(values, drug, draw):
    """Rows are records. Values are a vector or a records by outcomes array."""
    a, cell_weights = draw
    den = np.bincount(drug, weights=cell_weights, minlength=len(a))
    keep = den > 0
    if not a[keep].sum():
        raise ValueError("No observed drug-cell intersections in this draw")
    factor = np.divide(a, den, out=np.zeros(len(a), float), where=keep)
    weights = cell_weights * factor[drug]
    return (weights @ values) / a[keep].sum()
