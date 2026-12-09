# Supplementary Material 3. Reproducibility materials

Download `ESM_3.zip` from the [CBC revision release](https://github.com/hangfenglin95-del/vegf-pathway-resistance-architecture/releases/tag/v0.2.2), extract it, and run the analysis from the extracted directory.

This archive contains the scripts and frozen inputs for the harmonized experimental analyses, cross-series permutation tests, leading-edge analyses, paired glioblastoma permutation tests, and cell-marker sensitivity analyses. These analyses support Supplementary Material 2, Tables S13–S18.

The study data are derived from the public GEO accessions documented in Supplementary Material 2, Table S10. The directory `vegf_pathway_resistance_architecture/` contains the specific source files and derived inputs required by the scripts. The original analysis release documented in the manuscript is [v0.2.1](https://github.com/hangfenglin95-del/vegf-pathway-resistance-architecture/releases/tag/v0.2.1). Supplementary Material 2, Table S12, provides the frozen GEO search and screening record.

## Requirements

- Python 3.10 or later. The Python scripts use the standard library.
- R 4.6.1 with limma 3.68.5, edgeR 4.10.5, fgsea 1.38.0, BiocParallel 1.46.0, statmod 1.5.2, msigdbr 26.1.1, and babelgene 22.9, including their dependencies.
- The MSigDB 2026.1.Hs gene-set release, retrieved by msigdbr on first use.
- LibreOffice. The `soffice` executable must be available on PATH to read the GSE328515 XLS file.
- A UTF-8 locale for the output filenames.

## Run

Extract the archive. From the `ESM_3` directory, run:

```sh
python3 run_analysis.py results
```

The command uses one worker by default. On macOS or Linux, add `--workers 4` to parallelize the experimental analyses. The package reads the supplied inputs and writes its results to the specified output directory.

| Manuscript tables | Output |
| --- | --- |
| S13 | `正式实验情境/六条通路结果对照.tsv` and `正式实验情境/原模型复现与数据核对.tsv` |
| S14 | `外部复现检验/情境内精确标签置换.tsv` |
| S15 | `外部复现检验/六通路跨数据集推断.tsv` and `外部复现检验/数据集级NES符号翻转敏感性.tsv` |
| S16 | `leading_edge/重叠分析汇总.tsv`, `leading_edge/基因出现频率.tsv`, and the underlying gene lists |
| S17 | `gbm/患者级组间置换.tsv`, `gbm/配对转录组富集置换.tsv`, and `gbm/逐患者剔除.tsv` |
| S18 | `cell_markers/通路与细胞信号调整.tsv`, `cell_markers/细胞标记覆盖.tsv`, and `cell_markers/实验数据分离区室通路对照.tsv` |

`SHA256SUMS.txt` lists checksums for the distributed scripts and inputs.
