# Static_Barcode

Static-barcode lineage-tracing data of the CPTracer study: download and processing code, processed clone tables and the heatmap code for the **B**, **Hhex**, **BO**, **Bex** and **Mllt** series. The raw reads are deposited under NCBI BioProject [PRJNA1228300](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1228300).

The CP series is processed with the CPTracer pipeline and is described in that repository. The KOBC series is not included: its barcodes were combined with the sequences of the vector library, a step outside this pipeline.

| File | Content |
|---|---|
| `download_code.sh` | downloads the FASTQ of one series from ENA (section 2) |
| `run_static_barcode.sh` | barcode extraction, clustering, filters and clone table (section 3) |
| `HeatmapCode*.txt` | R code of the heatmaps (section 4) |

| Series | Mice (Experiments) |
|---|---|
| B | B1, B2, B3, B4 |
| Bs (B secondary) | B1s, B2s, B3s |
| Hhex (Hhex KO) | Hhex1, Hhex2, Hhex3, Hhex4 |
| BO (Bex4 OE) | BO1, BO2, BO3 |
| Bcl (Bcl2 OE) | Bcl1, Bcl2, Bcl3 |
| Bex (Bex4 KO) | Bex1, Bex2, Bex3 |
| Mllt (Mllt3 KO) | Mllt1, Mllt2, Mllt3, Mllt4 |

Each mouse has 28 samples (Lineages): HSC, MPP2, MPP3, MPP4, and B, G, P, R at weeks 4, 8, 12, 16, 20 and T at weeks 8, 12, 16, 20 (the Bex series has CLP as a 29th).

---

## 1. Requirements

| Software | Used for |
|---|---|
| curl, md5sum | download |
| Bartender 1.1 (`bartender_extractor_com`, `bartender_single_com`, `bartender_combiner_com`) | barcode extraction and clustering |
| Python 3 with openpyxl | filters, frequencies, Excel output |
| R with ComplexHeatmap, circlize, readxl | heatmaps |
| GNU Bash | scripts |

The processed tables were made on a Windows 10 PC under WSL with Ubuntu 18.04 (gcc 7.5, Python 3.6) with Bartender 1.1. The heatmaps were drawn with R 4.2–4.3 and ComplexHeatmap 2.14–2.16; with R 4.5.3 and ComplexHeatmap 2.26.1 the same seeds give the same k-means clusters. Build Bartender from source: <https://github.com/LaoZZZZZ/bartender-1.1> (`make all`, then put the `bartender_*` programs on your `PATH`).

Bartender's barcode clustering can differ slightly between computing environments (operating system and build): a few barcodes, mostly low-complexity T-rich ones, may be clustered differently. The differences arise mainly when the samples are combined (bartender_combiner), not in the per-sample clustering. In our comparisons of re-runs with the processed tables, about 0.1 % of barcodes or fewer were found in only one of the two, and 0.01–0.06 % of the values differed by more than 0.01 (log10 frequency).

---

## 2. Download

`download_code.sh` downloads the runs of one series from ENA (PRJNA1228300), checks their md5 and saves them as `<sample>_<run>.fastq.gz` in the folder given. An interrupted download continues where it stopped.

```bash
PREFIX='B[0-9]+'    bash download_code.sh B
PREFIX='B[0-9]+s'   bash download_code.sh Bs
PREFIX='BO[0-9]+'   bash download_code.sh BO
PREFIX='Bcl[0-9]+'  bash download_code.sh Bcl
PREFIX='Bex[0-9]+'  bash download_code.sh Bex
PREFIX='HA[0-9]+'   bash download_code.sh HA
PREFIX='Hhex[0-9]+' bash download_code.sh Hhex
PREFIX='Mllt[0-9]+' bash download_code.sh Mllt
```

`PREFIX` selects the mice of the series (a pattern on the sample name); the argument is the output folder. Use one folder per series.

---

## 3. Barcode extraction and clone table (`run_static_barcode.sh`)

Run in the folder of one series. The Lineages given set the column order; FASTQ of other Lineages are skipped. The output is written to `static_barcode/` (`<series>.xlsx`, sheet `BC`: Ex, barcode, log10 frequency per Lineage; `<series>_counts.csv`: counts).

```bash
L="P4 P8 P12 P16 P20 R4 R8 R12 R16 R20 G4 G8 G12 G16 G20 B4 B8 B12 B16 B20 T8 T12 T16 T20 HSC MPP2 MPP3 MPP4"

# B, Bs
BARCODE_PREFIX=GTG bash run_static_barcode.sh $L
# Hhex
BARCODE_PREFIX=G bash run_static_barcode.sh -f 1 $L
# Bcl
BARCODE_PREFIX="GTG GAC" bash run_static_barcode.sh $L
# BO
BARCODE_PREFIX="GTG GAC" bash run_static_barcode.sh -f 2 $L
# Bex
BARCODE_PREFIX="GTG GAC" COUNT_MODE=max MAX_EXCLUDE=CLP FREQ_BASE=raw bash run_static_barcode.sh $L CLP
# Mllt
BARCODE_PREFIX=G bash run_static_barcode.sh -f 3 $L
```

| Option | Meaning |
|---|---|
| `BARCODE_PREFIX` | keep only barcodes starting with these sequences (GTG: control; GAC, GGA, GCT: sgRNA or cDNA). Empty = all |
| `MIN_COUNT` | counts below it are set to 0 (default 50) |
| `-f <preset>` | contamination filter: barcodes detected only in Lineage samples that showed obvious contamination on visual inspection are removed per mouse. 1 = Hhex, 2 = BO, 3 = Mllt. Control and sgRNA / cDNA barcodes are filtered in exactly the same way |
| `COUNT_MODE=max`, `MAX_EXCLUDE` | instead of setting counts < `MIN_COUNT` to 0, remove barcodes whose largest count (without the Lineages in `MAX_EXCLUDE`) is below `MIN_COUNT` (default 4 in this mode) |
| `FREQ_BASE=raw` | frequency over every barcode of the Bartender output, before any filter |
| `-c` | start after Bartender, from the output of an earlier run (to change only the filters) |
| `CLEAN=1` | delete the decompressed FASTQ after extraction |

Control (GTG) and sgRNA / cDNA barcodes are read from the same FASTQ files, so both go through exactly the same processing and filters.

---

## 4. Heatmaps

Each code reads the table of one series, runs k-means, leaves out the clusters listed in `DROP`, and draws the control (GTG) and sgRNA / cDNA clones side by side in the order of `CL_ORDER`. `HeatmapCodeBs.txt` instead draws the HSC clones of the primary transplantation that are also found after secondary transplantation, primary and secondary side by side. Put the tables in the folder where the code is run.

| Code | Table |
|---|---|
| `HeatmapCodeB.txt` | `B.xlsx` |
| `HeatmapCodeBHSC.txt` | `B.xlsx` |
| `HeatmapCodeBs.txt` | `B.xlsx` and `Bs.xlsx` (both needed) |
| `HeatmapCodeBO.txt` | `BO.xlsx` |
| `HeatmapCodeBex.txt` | `Bex.xlsx` |
| `HeatmapCodeHhex.txt` | `HhexKO.xlsx` |
| `HeatmapCodeMllt.txt` | `Mllt.xlsx` |

Every table has its data in the sheet `BC`.

---

## 5. Citation

If you use these data or code, please cite the CPTracer study: *[citation to be added]*.

- Zhao L, Liu Z, Levy SF, Wu S. Bartender: a fast and accurate clustering algorithm to count barcode reads. *Bioinformatics* 2018;34:739–747. https://doi.org/10.1093/bioinformatics/btx655
- Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics* 2016;32:2847–2849. https://doi.org/10.1093/bioinformatics/btw313

## License

This project is licensed under the MIT License. Copyright (c) 2026 David T Scadden and Tsuyoshi Fukushima. See [LICENSE](LICENSE) for the full text.
