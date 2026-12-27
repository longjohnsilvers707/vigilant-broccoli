"""Atlas registry: bundled atlases, atlases fetched on demand, and atlases from your own files."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request
from functools import lru_cache
from importlib import resources
from pathlib import Path

from .atlas import Atlas, atlas_from_files

__all__ = ["load_atlas", "load_template", "list_atlases", "cache_dir", "fetch_atlas", "FETCHABLE"]

FETCHABLE = {
    "whs": {
        "title": "Waxholm Space atlas of the Sprague Dawley rat brain, v4 (Kleven et al. 2023)",
        "url": "https://gin.g-node.org/BrainGlobe/atlases/raw/master/whs_sd_rat_39um_v1.2.tar.gz",
        "sha256": "88a96ed404ff3d2afad5ae09d6c461ec29fbbdbb5ac9ef450f96b5b3a272a9fa",
        "size_mb": 222,
        "folder": "whs_sd_rat_39um_v1.2",
    },
}


def cache_dir() -> Path:
    """Where fetched atlases and mesh caches live: $RATMAP_HOME, else ~/.cache/ratmap."""
    d = Path(os.environ.get("RATMAP_HOME") or Path.home() / ".cache" / "ratmap")
    d.mkdir(parents=True, exist_ok=True)
    return d


def _bundled_dir():
    return resources.files("ratmap") / "data" / "atlases"


def _folder_for(name: str) -> Path | None:
    b = _bundled_dir() / name
    if b.is_dir() and (b / "labels.nii.gz").is_file():
        return Path(str(b))
    f = cache_dir() / "atlases" / name
    if (f / "labels.nii.gz").is_file():
        return f
    return None


def list_atlases() -> list[dict]:
    """All known atlases with their status (bundled, fetched, or available to fetch)."""
    out = []
    for d in sorted(_bundled_dir().iterdir(), key=lambda p: p.name):
        if (d / "atlas.json").is_file():
            m = json.loads((d / "atlas.json").read_text(encoding="utf-8"))
            out.append({"name": d.name, "title": m.get("title", d.name), "status": "bundled",
                        "resolution_mm": m.get("resolution_mm"), "strain": m.get("strain", "")})
    for name, info in FETCHABLE.items():
        f = cache_dir() / "atlases" / name / "atlas.json"
        if f.is_file():
            m = json.loads(f.read_text(encoding="utf-8"))
            out.append({"name": name, "title": m.get("title", name), "status": "fetched",
                        "resolution_mm": m.get("resolution_mm"), "strain": m.get("strain", "")})
        else:
            out.append({"name": name, "title": info["title"], "status": f"not downloaded (ratmap fetch {name}, "
                        f"~{info['size_mb']} MB)", "resolution_mm": None, "strain": ""})
    return out


@lru_cache(maxsize=8)
def _load_folder(path: str, name: str) -> Atlas:
    d = Path(path)
    meta = json.loads((d / "atlas.json").read_text(encoding="utf-8")) if (d / "atlas.json").is_file() else {}
    meta["_folder"] = str(d)  # lets figure code find template.nii.gz lazily
    return atlas_from_files(d / "labels.nii.gz", d / "structures.csv", meta, name)


def load_atlas(spec: str = "sigma", structures: str | None = None) -> Atlas:
    """Load an atlas by name (``sigma``, ``fischer344``, ``whs`` once fetched), by atlas folder, or from a
    label NIfTI path plus an optional structure table (``structures``)."""
    if isinstance(spec, Atlas):
        return spec
    p = Path(spec)
    if p.is_dir():
        return _load_folder(str(p.resolve()), p.name)
    if p.is_file():
        meta = {}
        sidecar = p.with_name(p.name.split(".")[0] + ".json")
        if sidecar.is_file():
            meta = json.loads(sidecar.read_text(encoding="utf-8"))
        meta["_folder"] = str(p.resolve().parent)
        return atlas_from_files(p, structures, meta)
    d = _folder_for(spec)
    if d is None:
        if spec in FETCHABLE:
            raise FileNotFoundError(f"the {spec!r} atlas is not downloaded yet; run `ratmap fetch {spec}` once")
        known = [a["name"] for a in list_atlases()]
        raise FileNotFoundError(f"unknown atlas {spec!r}; known atlases: {', '.join(known)}, or give a path to a "
                                f"label NIfTI file or atlas folder")
    return _load_folder(str(d), spec)


def _download(url: str, dest: Path, sha256: str | None, quiet=False):
    h = hashlib.sha256()
    req = urllib.request.Request(url, headers={"User-Agent": "ratmap"})
    with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as fh:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
            h.update(chunk)
            done += len(chunk)
            if not quiet and total:
                sys.stderr.write(f"\r  downloading {done / 1e6:6.0f} / {total / 1e6:.0f} MB")
                sys.stderr.flush()
    if not quiet:
        sys.stderr.write("\n")
    if sha256 and h.hexdigest() != sha256:
        dest.unlink(missing_ok=True)
        raise OSError(f"checksum mismatch for {url}: expected {sha256}, got {h.hexdigest()}")


def fetch_atlas(name: str, source: str | Path | None = None, factor: int = 3, quiet=False) -> Path:
    """Download (or convert a local copy of) an atlas that ratmap does not redistribute.

    ``source`` may be an already-downloaded ``.tar.gz`` or extracted folder, to skip the download."""
    if name not in FETCHABLE:
        raise KeyError(f"no fetcher for {name!r}; fetchable atlases: {', '.join(FETCHABLE)}")
    info = FETCHABLE[name]
    out = cache_dir() / "atlases" / name
    from .build import whs_from_brainglobe

    with tempfile.TemporaryDirectory(dir=cache_dir()) as tmp:
        tmp = Path(tmp)
        src = Path(source) if source else None
        if src is not None and src.is_dir() and not (src / "annotation.tiff").is_file():
            nested = src / info["folder"]
            if (nested / "annotation.tiff").is_file():
                src = nested
            else:
                raise FileNotFoundError(f"{src} has no annotation.tiff (expected an extracted {info['folder']} folder)")
        if src is not None and not src.exists():
            raise FileNotFoundError(f"--source {src} does not exist")
        if src is None or src.name.endswith((".tar.gz", ".tgz", ".gz")):
            tgz = src or tmp / "atlas.tar.gz"
            if src is None:
                if not quiet:
                    print(f"Downloading {info['title']} from {info['url']}", file=sys.stderr)
                _download(info["url"], tgz, info["sha256"], quiet)
            with tarfile.open(tgz) as tf:
                members = [m for m in tf.getmembers() if m.isfile() and Path(m.name).name in
                           ("annotation.tiff", "structures.csv", "metadata.json", "reference.tiff")]
                if len({Path(m.name).name for m in members} - {"reference.tiff"}) != 3:
                    raise OSError("archive does not look like a BrainGlobe atlas (annotation.tiff, structures.csv, "
                                  "metadata.json)")
                for m in members:
                    m.name = Path(m.name).name  # flatten; never extract outside tmp
                    if hasattr(tarfile, "data_filter"):  # Python 3.12+ (and patched 3.8-3.11)
                        tf.extract(m, tmp / "src", filter="data")
                    else:  # pragma: no cover - old Pythons; names are flattened above
                        tf.extract(m, tmp / "src")
            src = tmp / "src"
        if not quiet:
            print(f"Converting to a {0.039 * factor:.3f} mm label atlas ...", file=sys.stderr)
        if out.exists():
            shutil.rmtree(out)
        whs_from_brainglobe(src, out, factor)
    _load_folder.cache_clear()
    return out


def load_template(atlas: Atlas):
    """The atlas's greyscale template (uint8 array on the label grid), loaded on first use and cached.

    Looks for ``atlas.meta["template"]`` (a path, relative to the atlas folder unless absolute)."""
    cached = getattr(atlas, "_template_data", None)
    if cached is not None:
        return cached
    rel = atlas.meta.get("template")
    if not rel:
        raise ValueError(f"the {atlas.name} atlas has no template image, so it cannot be drawn as an underlay "
                         f"(re-run `ratmap fetch whs` for Waxholm; for your own atlas add \"template\" to "
                         f"atlas.json)")
    p = Path(rel)
    if not p.is_absolute():
        p = Path(atlas.meta.get("_folder", ".")) / p
    if not p.is_file():
        raise FileNotFoundError(f"template image {p} not found")
    import nibabel as nib
    import numpy as np

    img = nib.as_closest_canonical(nib.load(str(p)))
    data = np.asarray(img.dataobj)
    if data.shape != atlas.labels.shape:
        raise ValueError(f"template {p} has shape {data.shape}, labels have {atlas.labels.shape}")
    if data.dtype != np.uint8:
        lo, hi = np.percentile(data[atlas.labels > 0], [0.5, 99.5])
        data = np.clip((data - lo) / max(hi - lo, 1e-9) * 255, 0, 255).astype(np.uint8)
    atlas._template_data = data
    return data
