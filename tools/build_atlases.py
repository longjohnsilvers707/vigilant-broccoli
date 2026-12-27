"""Rebuild the atlases bundled in src/ratmap/data/atlases from their published releases.

Usage:
    python tools/build_atlases.py sigma <SIGMA_InVivo_Anatomical_Brain_Atlas.nii.gz> <..._Atlas.txt> \
        <whs structures.csv> [<SIGMA_InVivo_Anatomical_Brain_template.nii.gz>]
    python tools/build_atlases.py fischer344 <Fischer344_labels_v3.nii> <Fischer344_Label_Hierarchy.xlsx> \
        [<Fischer344_template.nii>]

The optional last argument is the atlas's greyscale MRI template, stored as template.nii.gz (uint8) on the
label grid for figure underlays.

SIGMA's anatomical labels reuse the Waxholm Space (v4) label ids and names, so its hierarchy (groups such
as "Hippocampal formation" or "Dorsal thalamus") is taken from the Waxholm structure table that BrainGlobe
distributes (whs_sd_rat_39um v1.2 structures.csv). Fischer 344 needs openpyxl to read its hierarchy sheet.
"""

import sys
from pathlib import Path

import nibabel as nib
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ratmap.atlas import Structure, read_structures  # noqa: E402
from ratmap.build import mean_downsample, mode_downsample, read_brainglobe_structures, write_atlas_folder  # noqa: E402

OUT = ROOT / "src" / "ratmap" / "data" / "atlases"

# Common region names that work on every bundled atlas, so one values table can be drawn on any of them.
# SIGMA and Waxholm share label names, so they share aliases (also used by ratmap.build for Waxholm).
from ratmap.build import WHS_ALIASES as SIGMA_ALIASES  # noqa: E402

F344_ALIASES = {
    "Hippocampus": ["Hippocampal CA Subfields", "Dentate Gyrus"],
    "Cortex": "Cortex",
    "Thalamus": "Thalamus",
    "Striatum": ["Caudoputamen", "Nucleus Accumbens"],
    "Hypothalamus": "Hypothalamus",
    "Cerebellum": "Cerebellum",
    "Midbrain": ["Midbrain", "Superior Colliculus", "Inferior Colliculus", "Periaqueductal Grey", "Substantia Nigra"],
    "Brainstem": ["Midbrain", "Superior Colliculus", "Inferior Colliculus", "Periaqueductal Grey",
                  "Substantia Nigra", "Pons", "Hindbrain", "Cochlear Nucleus"],
    "White matter": "Fibre tracts",
    "Corpus callosum": "Corpus Callosum/External Capsule",
    "Ventricles": "Ventricular system",
    "Olfactory bulb": "Olfactory Nuclei",
    "Septum": ["Medial Septum", "Lateral Septum"],
}

SIGMA_META = {
    "name": "sigma",
    "title": "SIGMA in vivo rat brain atlas (anatomical)",
    "species": "Rattus norvegicus",
    "strain": "Wistar",
    "modality": "in vivo T2-weighted MRI",
    "citation": "Barrière DA, Magalhães R, Novais A, et al. The SIGMA rat brain templates and atlases for "
                "multimodal MRI data analysis and visualization. Nat Commun 10, 5699 (2019).",
    "doi": "10.1038/s41467-019-13575-7",
    "url": "https://www.nitrc.org/projects/sigma_template",
    "license": "Redistributed with the permission of the SIGMA authors. Cite Barrière et al. 2019 when you use it.",
    "hierarchy": "Group structure from the Waxholm Space rat atlas v4 (Kleven et al., Nat Methods 2023), "
                 "whose label ids SIGMA shares.",
    # not brain tissue: optic/facial/cochlear/vestibular nerves, spinal cord, inner ear, and the rostral part of
    # label 76 (spinal trigeminal tract), which in SIGMA runs forward along the trigeminal nerve outside the brain
    "brain_exclude": [{"labels": [35, 41, 45, 119, 120, 121, 122]}, {"labels": [76], "y_min": -7.5}],
    "display_ap_min": -15.5,
    # mid-sagittal plane = centroid of the (symmetric) cerebellum, labels 4 and 5
    "midline_mm": 0.03941287538848117,
    "aliases": SIGMA_ALIASES,
}

F344_META = {
    "name": "fischer344",
    "title": "Fischer 344 rat brain MRI atlas, v3",
    "species": "Rattus norvegicus",
    "strain": "Fischer 344",
    "modality": "in vivo MRI average of 41 rats",
    "citation": "Goerzen D, Fowler C, Devenyi GA, et al. An MRI-derived neuroanatomical atlas of the Fischer 344 "
                "rat brain. Sci Rep 10, 6952 (2020). Data: Zenodo 10.5281/zenodo.3700210.",
    "doi": "10.1038/s41598-020-63965-x",
    "url": "https://zenodo.org/records/3700210",
    "license": "CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: block-mode downsampled "
               "from 60 um to 120 um, reoriented to RAS, hierarchy table rebuilt from the published sheet "
               "(substantia nigra moved from 'Hippocampal' to 'Midbrain', fimbria to 'Fibre Tract'; group "
               "names reworded, e.g. 'Cerebellar' -> 'Cerebellum').",
    "brain_exclude": [{"match": ["nerve"]}],
    "aliases": F344_ALIASES,
}


def build_sigma(nii, txt, whs_csv, template=None):
    img = nib.as_closest_canonical(nib.load(nii))
    lab = np.asarray(img.dataobj).astype(np.int16)
    sig = read_structures(txt)
    whs = read_brainglobe_structures(whs_csv)
    st = {}
    for i, s in sig.items():
        w = whs.get(i)
        st[i] = Structure(i, s.name.strip(), w.acronym if w else "", w.parent if w else None, s.color)
    st[76].parent = 1011  # spinal trigeminal tract: not in WHS v4; white matter of the brainstem
    for i, w in whs.items():
        if i not in st:
            st[i] = Structure(i, w.name.strip(), w.acronym, w.parent)
    tmpl = None
    if template:
        t = nib.as_closest_canonical(nib.load(template))
        if t.shape != lab.shape or not np.allclose(t.affine, img.affine, atol=1e-4):
            raise ValueError("SIGMA template is not on the label grid")
        tmpl = np.asarray(t.dataobj, dtype=np.float32)
    return write_atlas_folder(OUT / "sigma", lab, img.affine, st, SIGMA_META, template=tmpl)


def build_fischer(nii, xlsx, template=None):
    import openpyxl

    img = nib.load(nii)
    L = np.asarray(img.dataobj)
    L = np.rint(L).astype(np.int32)
    ds = mode_downsample(L, 2)
    # The v3 NIfTI header has its x and z rows swapped (it reports axis 0 as superior and axis 2 as right).
    # Axis 0 spans 17.2 mm (the brain's width) and axis 2 spans 12.7 mm (its height), and the left/right label
    # pairs only land in the correct hemispheres with the rows swapped back, so swap them (checked in
    # tests/test_atlases.py::test_fischer_orientation).
    A0 = img.affine.copy()[[2, 1, 0, 3]]
    A = A0.copy()
    A[:3, :3] = A0[:3, :3] * 2
    A[:3, 3] = A0[:3, :3] @ np.full(3, 0.5) + A0[:3, 3]  # centre of the first 2x2x2 block
    ws = openpyxl.load_workbook(xlsx, read_only=True).worksheets[0]
    rows = list(ws.iter_rows(values_only=True))[1:]
    st, groups = {}, {}
    nid = 30000
    fix_region = {"SNR": "Midbrain", "fi": "Fibre Tract"}
    group_names = {"Cerebellar": "Cerebellum", "Cortical": "Cerebral cortex", "Ventricular": "Ventricular system",
                   "Fibre Tract": "Fibre tracts", "Olfactory": "Olfactory regions",
                   "Forebrain": "Subcortical forebrain", "Hippocampal Formation": "Hippocampal formation",
                   "Midbrain": "Diencephalon and midbrain", "Hindbrain": "Hindbrain region", "Nerve": "Cranial nerves"}
    for left, right, acr, name, _matter, region, *_ in rows:
        if left is None:
            continue
        acr, name = str(acr).strip(), str(name).strip()
        region = fix_region.get(acr, str(region).strip())
        if region not in groups:
            gid = 20000 + len(groups)
            groups[region] = gid
            st[gid] = Structure(gid, group_names.get(region, region), "", 10000)
        g = groups[region]
        left, right = int(left), int(right)
        if left == right:
            st[left] = Structure(left, name, acr, g)
        else:
            nid += 1
            st[nid] = Structure(nid, name, acr, g)
            st[left] = Structure(left, f"{name} (left)", f"{acr}-L", nid)
            st[right] = Structure(right, f"{name} (right)", f"{acr}-R", nid)
    st[10000] = Structure(10000, "Brain", "", None)
    tmpl = None
    if template:
        t = nib.load(template)
        # the template's own header is already correct: it equals the label affine with x/z rows swapped back,
        # which independently confirms the label fix above
        if t.shape != img.shape or not np.allclose(t.affine, A0, atol=1e-4):
            raise ValueError("Fischer 344 template is not on the (corrected) label grid")
        tmpl = mean_downsample(np.asarray(t.dataobj, dtype=np.float32), 2)
    return write_atlas_folder(OUT / "fischer344", ds, A, st, F344_META, template=tmpl)


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "sigma":
        print(build_sigma(*sys.argv[2:6]))
    elif which == "fischer344":
        print(build_fischer(*sys.argv[2:5]))
    else:
        raise SystemExit(__doc__)
