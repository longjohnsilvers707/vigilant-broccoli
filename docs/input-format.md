# Input format

ratmap reads one table: **one row per region**. CSV (comma) or TSV (tab) both work, and column names are
not case-sensitive. Excel users: *File → Save As → CSV UTF-8*.

## One value per region

```csv
region,value,p
Hippocampus,1.8,0.002
Cortex,0.6,0.04
Thalamus,-0.4,0.3
```

The value column can be called `value`. If the table has exactly one numeric column (besides `p`), it is
used automatically. Otherwise choose one with `--value-column`:

```bash
ratmap slices table.csv -o fig --value-column volume_mm3
```

## Two groups: ratmap computes the change

```csv
region,control,treated,p
Hippocampus,2.0,6.1,0.00008
Cortex,1.0,1.9,0.004
```

```bash
ratmap slices table.csv -o fig --groups control,treated               # fold change treated / control
ratmap slices table.csv -o fig --groups control,treated --transform percent
```

The reference group comes first. Columns may also be named `control_mean` and `treated_mean`.

| `--transform` | Colour value | Written as | Default for |
|---|---|---|---|
| `fold` | log2(B/A), so 0.5× and 2× sit equally far from 1× | `2.00×` | `--groups` |
| `log2fold` | log2(B/A) | `+1.00` | |
| `percent` | 100·(B−A)/A | `+35%` | |
| `difference` | B−A | `+0.42` | |
| `none` | the value itself | `0.42` | a single value column |

With a single column, `--transform fold` means the column already holds ratios (such as 1.8), and
`percent` or `difference` mean it already holds changes. Changes are drawn on a diverging scale centred on 0.

## Optional columns

| Column (aliases) | Meaning |
|---|---|
| `hemisphere` (`hemi`, `side`) | `left`, `right` or `both`. Use two rows (`Hippocampus,left,...` and `Hippocampus,right,...`) for separate hemispheres. |
| `p` (`p_value`, `pval`, `q`, `fdr`) | Stars: \* <0.05, \*\* <0.01, \*\*\* <0.001, \*\*\*\* <0.0001; otherwise "ns" (no star drawn). |
| `sig` (`significance`, `stars`) | Your own stars or label, used instead of `p`. |
| `note` (`notes`, `comment`) | Free text shown on hover in the interactive page. |

Rows whose region starts with `#` are skipped, so you can comment rows out.

## Region names

The `region` column is matched to the atlas in this order:

1. the names in your region set (`--regions`);
2. the common names that work on every atlas (Hippocampus, Cortex, Thalamus, Striatum, Hypothalamus,
   Cerebellum, Midbrain, Brainstem, White matter, Corpus callosum, Ventricles, Olfactory bulb, Septum);
3. an exact atlas structure name or acronym (groups include all of their sub-structures);
4. a unique atlas group or structure whose name contains your word.

A typo stops with a suggestion:

```
ratmap: error: 'Hipocampus' is not a structure name or acronym in the sigma atlas.
Did you mean: 'Hypothalamus', 'Hippocampal region', 'Hippocampal formation', ...?
```

Always run `ratmap check` first: it lists every region with its voxel count, volume in mm³ and the number of
atlas labels it used (`-v` lists the labels themselves).

## Overlaps

If two regions share voxels (for example "Cortex" and "Motor cortex"), the shared voxels are drawn as the
**smaller** region, and ratmap prints a warning saying how many voxels overlapped.
