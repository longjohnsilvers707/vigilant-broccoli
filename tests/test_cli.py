import pytest

from ratmap.cli import main


@pytest.fixture
def examples(tmp_path):
    d = tmp_path / "ex"
    assert main(["example", str(d)]) == 0
    return d


def test_listing_commands(capsys):
    for args in (["atlases"], ["presets"], ["palettes"], ["labels", "sigma", "--search", "hippoc"],
                 ["labels", "fischer344", "--tree", "--search", "Cerebellum"]):
        assert main(args) == 0
    out = capsys.readouterr().out
    assert "sigma-dissection" in out and "Hippocampal formation" in out and "ratmap-purple" in out


def test_version(capsys):
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0
    assert "ratmap" in capsys.readouterr().out


def test_example_files(examples):
    names = {p.name for p in examples.iterdir()}
    assert {"dissection_synthetic.csv", "major_regions_synthetic.csv", "custom_regions.json"} <= names


def test_check(examples, tmp_path, capsys):
    nii = tmp_path / "map.nii.gz"
    assert main(["check", str(examples / "dissection_synthetic.csv"), "--regions", "sigma-dissection",
                 "--groups", "control,treated", "--save-nifti", str(nii), "-v"]) == 0
    out = capsys.readouterr().out
    assert "32295" in out and "Hippocampus" in out and nii.is_file()
    assert main(["check", str(examples / "major_regions_synthetic.csv"), "--atlas", "fischer344"]) == 0
    assert main(["check", str(examples / "custom_regions_synthetic.csv"), "--regions",
                 str(examples / "custom_regions.json")]) == 0


def test_slices(examples, tmp_path):
    out = tmp_path / "fig"
    assert main(["slices", str(examples / "major_regions_synthetic.csv"), "-o", str(out), "--formats", "png",
                 "--cmap", "magma", "--coronal", "2", "--dpi", "80"]) == 0
    assert (tmp_path / "fig.png").stat().st_size > 1000


def test_errors_exit_2(examples, tmp_path, capsys):
    bad = tmp_path / "bad.csv"
    bad.write_text("region,value\nHipocampus,1\n", encoding="utf-8")
    assert main(["check", str(bad)]) == 2
    err = capsys.readouterr().err
    assert "Did you mean" in err and not err.startswith('ratmap: error: "')
    assert main(["check", str(examples / "dissection_synthetic.csv"), "--groups", "control,missing"]) == 2
    assert main(["check", str(examples / "major_regions_synthetic.csv"), "--atlas", "nosuch"]) == 2
