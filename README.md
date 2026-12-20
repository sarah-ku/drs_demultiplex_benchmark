# Code for "Benchmarking and IVT-based recalibration of barcode demultiplexing for nanopore direct RNA sequencing"

The analysis and figure code of the paper. The data it reads are on Zenodo (https://doi.org/10.5281/zenodo.22979500), and the tool that came out of the work, IVTunes, has its own repository (https://github.com/James-Bryson/IVTunes).

| Folder | What it does |
|---|---|
| `figures/` | Draws the main and supplementary figures from the summary tables |
| `analysis/` | Builds those summary tables from the per-read data |
| `upstream/` | How the per-read data were made from the raw signal (for reference) |

## Setting up

Tested with Python 3.14 and the package versions in `requirements.txt`:

```
pip install -r requirements.txt
```

The figures use the Arial font.

## Drawing the figures

Download `figure_data.zip` from the Zenodo record and unpack it inside `figures/`, so that there is a folder `figures/data`. Then:

```
cd figures/main/code
python run_all.py
cd ../../supplementary/code
python run_all.py
```

Each script writes its figure, as PNG and PDF, to an `output` folder beside it. A script can also be run on its own.

## Rebuilding the tables

Download the other files of the Zenodo record into a folder `data` at the top of this repository (or set `MM_DATA` to wherever they are). Then:

```
cd analysis
bash run_all.sh
```

This takes about ten minutes. It builds a per-read table in `analysis/cache` and writes the summary tables to `analysis/tables`, among them the ones in `figure_data.zip`. Several steps also draw working versions of figures into `analysis/figures`; the published figures are the ones drawn by the code in `figures/`.

One supplementary figure also uses tables made under two alternative ground truths. They are rebuilt by the same script with another setting:

```
MM_REF=seg3 MM_OUT=out_seg3 bash run_all.sh
MM_REF=unsplit MM_OUT=out_unsplit bash run_all.sh
```

## Upstream

The scripts in `upstream/` are the ones that produced the files on Zenodo: basecalling with Dorado, mapping with minimap2, demultiplexing with WarpDemuX and SeqTagger, and assembling the master table. They need the raw data (ENA, PRJEB127391) and are written for our own cluster, so read them as a record of what was run rather than something to run as it is.

## A note on names

The code grew with the project, and some names inside it are older than the paper's wording:

- "shipped", "original" or "default" thresholds and settings are the published ones.
- "the rule", or "the abundance-corrected rule", is IVT normalisation.
- "reference reads" and "reference sets" are ground-truth reads. The paper's ground truth is called `aln80`, and the two alternatives `seg3` and `unsplit`.
- "tools" are the two demultiplexing methods.
- The figure numbers in the names of the analysis scripts are those of an earlier draft.
