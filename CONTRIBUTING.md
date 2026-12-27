# Contributing

Bug reports, atlas requests and pull requests are welcome.

**Reporting a problem:** open an issue with the command you ran, the full error message, and (if you can)
a small CSV that reproduces it. Synthetic numbers are fine. Please do not post unpublished data.

**Development setup:**

```bash
git clone https://github.com/longjohnsilvers707/vigilant-broccoli.git
cd vigilant-broccoli
pip install -e ".[dev]"
pytest                    # 3D tests run when PyVista can open an off-screen window
ruff check src tests
python examples/make_gallery.py   # regenerates docs/images
```

**Adding an atlas:** it must have a licence that allows redistribution, or be added as a download (see
`ratmap fetch` in `src/ratmap/registry.py`). Put the conversion in `tools/build_atlases.py` or
`src/ratmap/build.py` so it can be reproduced, add an `ATTRIBUTION.txt` next to the data, and list the atlas
in `ATLASES.md` and `docs/atlases.md`.

**Style:** keep functions documented and tested, and keep messages written for people who are not
programmers.
