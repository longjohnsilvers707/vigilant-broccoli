# Atlas data: attribution and licences

The ratmap code is MIT licensed. The atlas data it ships or downloads are **not** covered by that licence
and keep their authors' terms. Cite the atlas papers in any work that uses them.

## SIGMA in vivo rat brain atlas (bundled: `src/ratmap/data/atlases/sigma`)

- Barrière DA, Magalhães R, Novais A, Marques P, Selingue E, Geffroy F, Marques F, Cerqueira J, Sousa JC,
  Boumezbeur F, Bottlaender M, Jay TM, Cachia A, Sousa N, Mériaux S. *The SIGMA rat brain templates and
  atlases for multimodal MRI data analysis and visualization.* Nat Commun 10, 5699 (2019).
  doi:10.1038/s41467-019-13575-7
- Redistributed in ratmap with the permission of the SIGMA authors.
- ratmap includes the anatomical label volume (converted to int16 NIfTI, RAS), the label names and colours,
  and a group hierarchy taken from the Waxholm Space v4 structure table (Kleven et al. 2023), whose label
  ids SIGMA shares.

## Fischer 344 rat brain MRI atlas (bundled: `src/ratmap/data/atlases/fischer344`)

- Goerzen D, Fowler C, Devenyi GA, Germann J, Madularu D, Chakravarty MM, Near J. *An MRI-derived
  neuroanatomical atlas of the Fischer 344 rat brain.* Sci Rep 10, 6952 (2020).
  doi:10.1038/s41598-020-63965-x
- Data: Zenodo, doi:10.5281/zenodo.3700210 (v3).
- Licence: **Creative Commons Attribution 4.0 International (CC BY 4.0)**,
  https://creativecommons.org/licenses/by/4.0/
- Changes made for ratmap:
  - block-mode downsampled from 60 µm to 120 µm;
  - the x and z rows of the NIfTI header swapped back (the v3 header reports them swapped), then
    reoriented to RAS;
  - the label hierarchy rebuilt from the published sheet, with substantia nigra moved to "Midbrain",
    fimbria to "Fibre Tract", and group names reworded.

  Details are in [docs/atlases.md](docs/atlases.md).

## Waxholm Space atlas of the Sprague Dawley rat brain, v4 (not bundled)

- Kleven H, Bjerke IE, Clascá F, Groenewegen HJ, Bjaalie JG, Leergaard TB. *Waxholm Space atlas of the rat
  brain: a 3D atlas supporting cross-modal integration.* Nat Methods 20, 1822–1829 (2023).
  doi:10.1038/s41592-023-02034-3
- Not redistributed. `ratmap fetch whs` downloads the BrainGlobe copy (whs_sd_rat_39um v1.2) to your
  computer. Use it under the Waxholm Space terms published at https://www.nitrc.org/projects/whs-sd-atlas
  and EBRAINS.
