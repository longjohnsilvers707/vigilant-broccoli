"""Smoothed surface meshes of mapped regions (marching cubes + Taubin smoothing), cached on disk."""

from __future__ import annotations

import hashlib
import json
import warnings

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from skimage.measure import marching_cubes

from .registry import cache_dir

__all__ = ["region_meshes", "surface"]

MESH_VERSION = 2


def taubin(v, f, it=8, lam=0.5, mu=-0.53):
    """Volume-preserving Laplacian smoothing (Taubin 1995)."""
    n = len(v)
    e = np.vstack([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    e = np.vstack([e, e[:, ::-1]])
    W = sparse.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    W.data[:] = 1.0
    deg = np.asarray(W.sum(1)).ravel()
    deg[deg == 0] = 1
    for _ in range(it):
        for k in (lam, mu):
            v = v + k * (W @ v / deg[:, None] - v)
    return v


def surface(atlas, mask, centre, sigma=1.0, step=1, smooth_it=8):
    """Smoothed isosurface of a voxel mask -> (verts in RAS mm minus ``centre``, faces) or None."""
    pad = 3
    m = ndi.gaussian_filter(np.pad(mask.astype(np.float32), pad), sigma)
    if m.max() < 0.5:
        return None
    with warnings.catch_warnings():  # scikit-image's lookup tables trip a NumPy >= 2.5 deprecation
        warnings.simplefilter("ignore", DeprecationWarning)
        v, f, _, _ = marching_cubes(m, 0.5, step_size=step, allow_degenerate=False)
    v = taubin(v, f, it=smooth_it) - pad
    ras = np.c_[atlas.xs[0] + atlas.vox[0] * v[:, 0], atlas.ys[0] + atlas.vox[1] * v[:, 1],
                atlas.zs[0] + atlas.vox[2] * v[:, 2]] - centre
    return ras.astype(np.float32), f.astype(np.int32)


def keep_big(mask, frac=0.02):
    """Drop specks: keep connected pieces with at least ``frac`` of the largest piece."""
    lab, n = ndi.label(mask)
    if n <= 1:
        return mask
    sz = ndi.sum(mask, lab, range(1, n + 1))
    return np.isin(lab, 1 + np.flatnonzero(sz >= frac * sz.max()))


def _crosses_midline(atlas, mask) -> bool:
    """True for midline structures (vermis, brainstem ...) that should stay one piece."""
    near = np.abs(atlas.grid(0) - atlas.midline) <= 1.5 * atlas.vox[0]
    return (mask & near).sum() > 0.03 * mask.sum()


def region_meshes(hm, step: int = 1, smooth_it: int = 12, use_cache: bool = True):
    """Meshes for every mapped region, split into left and right pieces unless the region straddles the
    midline. Returns (pieces, shell, centre); each piece is dict(k, region, side, verts, faces) with ``k``
    the 0-based region index. Coordinates are RAS mm relative to the brain centre."""
    A = hm.atlas
    disp = A.display_mask()
    ii = np.argwhere(disp)
    centre = np.array([A.xs[ii[:, 0]].mean(), A.ys[ii[:, 1]].mean(), A.zs[ii[:, 2]].mean()])
    key = hashlib.sha1()
    key.update(json.dumps([MESH_VERSION, A.name, list(A.labels.shape), step, smooth_it]).encode())
    key.update(np.ascontiguousarray(hm.index).tobytes())
    key.update(np.packbits(disp).tobytes())
    f = cache_dir() / "meshes" / f"{key.hexdigest()}.npz"
    if use_cache and f.is_file():
        z = np.load(f, allow_pickle=False)
        meta = json.loads(str(z["meta"]))
        pieces = [dict(m, verts=z[f"v{i}"], faces=z[f"f{i}"]) for i, m in enumerate(meta)]
        return pieces, dict(verts=z["shell_v"], faces=z["shell_f"]), centre
    pieces = []
    for k, r in enumerate(hm.regions):
        m = r.mask
        if r.entry.hemisphere:
            parts = [(r.entry.hemisphere, m)]
        elif _crosses_midline(A, m):
            parts = [("", m)]
        else:
            parts = [("L", m & (A.grid(0) < A.midline)), ("R", m & (A.grid(0) >= A.midline))]
        for side, pm in parts:
            if not pm.any():
                continue
            s = surface(A, keep_big(pm), centre, step=step, smooth_it=smooth_it)
            if s is not None:
                pieces.append(dict(k=k, region=r.name, side=side, verts=s[0], faces=s[1]))
    sv, sf = surface(A, disp, centre, sigma=1.6, step=step, smooth_it=smooth_it)
    if use_cache:
        f.parent.mkdir(parents=True, exist_ok=True)
        arrays = {f"v{i}": p["verts"] for i, p in enumerate(pieces)} | {f"f{i}": p["faces"] for i, p in enumerate(pieces)}
        meta = [{kk: p[kk] for kk in ("k", "region", "side")} for p in pieces]
        tmp = f.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, meta=json.dumps(meta), shell_v=sv, shell_f=sf, **arrays)
        tmp.replace(f)
    return pieces, dict(verts=sv, faces=sf), centre
