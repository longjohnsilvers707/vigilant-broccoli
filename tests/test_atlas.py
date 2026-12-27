import numpy as np
import pytest

from ratmap.atlas import Atlas, atlas_from_files, read_structures


def test_read_csv_with_hierarchy(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text("id,name,acronym,parent,color\n1,Alpha,A,10,ff0000\n10,Group,G,,\n", encoding="utf-8")
    st = read_structures(p)
    assert st[1].name == "Alpha" and st[1].acronym == "A" and st[1].parent == 10 and st[1].color == "#ff0000"
    assert st[10].parent is None


def test_read_tsv(tmp_path):
    p = tmp_path / "s.tsv"
    p.write_text("id\tname\n5\tFive\n", encoding="utf-8")
    assert read_structures(p)[5].name == "Five"


def test_read_itk_snap(tmp_path):
    p = tmp_path / "l.txt"
    p.write_text('# ITK-SnAP Label Description File\n'
                 '    0     0    0    0        0  0  0    "Clear Label"\n'
                 '    7   255   52   39        1  1  0    "Some tract"\n', encoding="utf-8")
    st = read_structures(p)
    assert list(st) == [7]
    assert st[7].name == "Some tract" and st[7].color == "#ff3427"


def test_read_plain(tmp_path):
    p = tmp_path / "l.txt"
    p.write_text("0 background\n3 Third thing\n4: Fourth\n", encoding="utf-8")
    st = read_structures(p)
    assert st[3].name == "Third thing" and st[4].name == "Fourth" and 0 not in st


def test_read_empty_fails(tmp_path):
    p = tmp_path / "e.txt"
    p.write_text("nothing useful here\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_structures(p)


def test_lookup_and_descendants(toy_atlas):
    A = toy_atlas
    assert A.lookup("Blobs") == {1, 2}
    assert A.lookup("bl") == {1, 2}  # acronym, case-insensitive
    assert A.lookup(1) == {1}
    assert A.lookup("3") == {3}
    assert A.descendants(100) == {100, 1, 2}
    with pytest.raises(KeyError, match="Did you mean"):
        A.lookup("Left blobb")
    with pytest.raises(KeyError):
        A.lookup(999)


def test_resolve_name_word_match(toy_atlas):
    # "blob" is not an exact name: whole-word match prefers the top-level hit (the group)
    assert toy_atlas.resolve_name("blob") == {1, 2}
    assert toy_atlas.resolve_name("Midline") == {3}
    with pytest.raises(KeyError):
        toy_atlas.resolve_name("cortex")


def test_match_regex(toy_atlas):
    assert toy_atlas.match("^left") == {1}


def test_brain_excludes_and_midline(toy_atlas):
    A = toy_atlas
    assert not A.brain[0, 0, 0]  # nerve root excluded
    assert A.brain[1, 1, 1]
    assert abs(A.midline) < 1e-9
    assert A.voxel_volume == 1.0


def test_unknown_labels_get_placeholder_names():
    L = np.zeros((3, 3, 3), int)
    L[1, 1, 1] = 9
    A = Atlas(L, np.eye(4), {})
    assert A.structures[9].name == "label 9"


def test_oblique_affine_rejected():
    A = np.eye(4)
    A[0, 1] = 0.3
    with pytest.raises(ValueError, match="oblique"):
        Atlas(np.zeros((2, 2, 2), int), A, {})


def test_non_ras_rejected_but_files_are_reoriented(tmp_path):
    import nibabel as nib

    A = np.diag([-1.0, 1, 1, 1])
    with pytest.raises(ValueError):
        Atlas(np.zeros((2, 2, 2), int), A, {})
    L = np.zeros((4, 3, 2), np.int16)
    L[0, 0, 0] = 5
    nib.save(nib.Nifti1Image(L, A), tmp_path / "lab.nii.gz")
    at = atlas_from_files(tmp_path / "lab.nii.gz")
    assert at.labels.shape == (4, 3, 2) and at.vox[0] > 0
    assert at.labels[3, 0, 0] == 5  # flipped along x


def test_non_integer_labels_rejected():
    with pytest.raises(ValueError, match="non-integer"):
        Atlas(np.full((2, 2, 2), 0.5), np.eye(4), {})


def test_tree(toy_atlas):
    names = [(d, s.name) for d, s in toy_atlas.tree()]
    assert (0, "Blobs") in names and (1, "Left blob") in names
