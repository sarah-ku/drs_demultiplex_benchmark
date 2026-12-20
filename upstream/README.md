# Upstream

How the files on Zenodo were made from the raw signal, in the order the steps were run. The scripts need the raw data and were written for our own cluster, so they are a record of what was run rather than something to run as it is.

| Step | Script | What it makes |
|---|---|---|
| Basecalling | `basecall.sh`, `qc_basecall_v6.sh` | Basecalled reads (Dorado 2.0.1, model `rna004_sup@v6.0.0`, with poly(A) estimation), and a check of them |
| Mapping | `align_drs_bam.sh`, `extract_mapping_table.sh` | Reads mapped with minimap2 to the four genomes and the IVT sequences together, and a per-read table of the mapping |
| Demultiplexing | `run_warpdemux.sh`, `run_seqtagger.sh` | Each method's own output, run on the raw signal (`warpdemux_output_*.zip` and `seqtagger_output_*.tsv.gz` on Zenodo) |
| Read metrics | `extract_read_metrics.sh` | Per-read quality and poly(A) tail length |
| Master table | `assemble_master.py` | The per-read table of one flow cell; the four together are `master_table.tsv.gz` |
| Condensed WarpDemuX table | `make_wdx_raw_predictions.py` | `warpdemux_predictions_condensed.tsv.gz` |
| Segment tables | `adapter_labels.sh` | `alignment_segments_FC*.tsv.gz` |
