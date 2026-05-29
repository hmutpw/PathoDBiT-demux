# PathoDBiT-demux

Barcode and UMI extraction tool for **Patho-DBiT** (Pathology-compatible Deterministic Barcoding in Tissue) spatial transcriptomics data.

Parses paired-end FASTQ files, extracts spatial barcodes (BarcodeA + BarcodeB) and UMIs from Read2 using anchor-guided fuzzy matching, and outputs paired FASTQ files ready for alignment.

## Read2 structure

Patho-DBiT Read2 encodes the spatial barcode information in the following structure:

```
5'─[ PCR Primer (22bp) ][ UMI (10bp) ][ BarcodeB (8bp) ][ Linker2 (30bp) ][ BarcodeA (8bp) ][ Linker1 (30bp) ][ cDNA ]─3'
```
Please see [read2 format](https://github.com/Zhiliang-Bai/Patho-DBiT/blob/main/Sequence%20alignment/Reformat_Read2.md)

The tool uses **edlib** fuzzy alignment to locate the anchor sequences (Primer, Linker2, Linker1), then extracts UMI and barcodes relative to anchor positions.

## Features

- **Anchor-guided extraction**: Uses edlib semi-global alignment to locate Primer, Linker2, and Linker1 with configurable mismatch tolerance
- **Barcode whitelist rescue**: When the extracted barcode doesn't match the whitelist, scans nearby positions for a valid barcode
- **Whitelist filtering** (`--filter_output`): Only output reads with barcodes matching the spatial barcode whitelist, reducing downstream file sizes by ~25%
- **Paired R1/R2 output**: Maintains R1/R2 pairing throughout; BC/UMI embedded in read headers (`@readID_BCB+BCA_UMI`)
- **IsoEM-compatible output** (`--bc2umi_out`): Generates a read-to-barcode-to-UMI mapping file for transcript quantification with IsoEM
- **Fast**: Written in C++ with parallel gzip I/O via pigz. Processes ~4M read pairs/min

## Dependencies

- **edlib** (C library for sequence alignment): [https://github.com/Martinsos/edlib](https://github.com/Martinsos/edlib)
- **pigz** (parallel gzip): used for compressed FASTQ I/O
- **g++** with C++11 support

If using conda:
```bash
conda install -c bioconda edlib
conda install -c conda-forge pigz
```

## Build

```bash
# With conda environment (edlib installed via conda)
conda activate your-env
make

# Or specify paths manually
make PREFIX=/path/to/edlib/install
```

This produces the `patho-dbit-demux` binary in the current directory.

## Usage

```
patho-dbit-demux \
    --r1_in <R1.fq.gz>       Input R1 FASTQ (required)
    --r2_in <R2.fq.gz>       Input R2 FASTQ (required)
    --r1_out <R1.out.fq>     Output R1 FASTQ (required)
    --r2_out <R2.out.fq>     Output R2 FASTQ, trimmed after Linker1 (required)
    --tsv_out <debug.tsv>    Output debug TSV with anchor positions (required)
    --bc2umi_out <bc2umi.tsv>  Output read_id -> barcode -> UMI mapping
    --wb <barcodeB.txt>       Whitelist for BarcodeB (one per line)
    --wa <barcodeA.txt>       Whitelist for BarcodeA (one per line)
    --barcode_whitelist <barcodes.txt>  Full barcode whitelist (BCB+BCA, 16bp)
    --filter_output           Only write whitelist-matched reads to FASTQ/bc2umi
    --max_name_mismatch       Abort if R1/R2 read IDs don't match
    --threads <N>             Number of pigz threads for gzip I/O (default: 4)
    --primer <seq>            PCR primer sequence (default: CAAGCGTTGGCTTCTCGCATCT)
    --linker2 <seq>           Linker2 sequence (default: ATCCACGTGCTTGAGAGGCCAGAGCATTCG)
    --linker1 <seq>           Linker1 sequence (default: GTGGCCGATGTTTCGCATCGGCGTACGACT)
    --umi_len <N>             UMI length (default: 10)
    --bc_len <N>              Barcode length (default: 8)
    --mismatch_rate <float>   Max edit distance rate for anchor matching (default: 0.15)
```

## Examples

### Basic extraction (all reads)

```bash
patho-dbit-demux \
    --r1_in Sample_R1.fq.gz \
    --r2_in Sample_R2.fq.gz \
    --r1_out Sample_R1.clean.fq \
    --r2_out Sample_R2.clean.fq \
    --tsv_out Sample.barcode.tsv \
    --bc2umi_out Sample.bc2umi.tsv \
    --wb barcode_B.txt \
    --wa barcode_A.txt \
    --threads 8
```

### With whitelist filtering (recommended for production)

Only output reads whose extracted barcode matches the spatial whitelist. This reduces downstream file sizes and speeds up STAR alignment and quantification.

```bash
patho-dbit-demux \
    --r1_in Sample_R1.fq.gz \
    --r2_in Sample_R2.fq.gz \
    --r1_out Sample_R1.clean.fq \
    --r2_out Sample_R2.clean.fq \
    --tsv_out Sample.barcode.tsv \
    --bc2umi_out Sample.bc2umi.tsv \
    --wb barcode_B.txt \
    --wa barcode_A.txt \
    --barcode_whitelist Spatial_barcode_100x100.txt \
    --filter_output \
    --max_name_mismatch \
    --threads 8

# Compress afterward with pigz for storage
pigz -p 8 Sample_R1.clean.fq Sample_R2.clean.fq Sample.barcode.tsv Sample.bc2umi.tsv
```

### Generating barcode whitelists

The `--wb` and `--wa` files contain the individual 8bp BarcodeB and BarcodeA sequences. Generate them from the full spatial barcode file:

```bash
# For 100x100 grid (10,000 barcodes)
awk '{print substr($1,1,8)}' Spatial_barcode_100x100.txt | sort -u > barcode_B.txt
awk '{print substr($1,9,8)}' Spatial_barcode_100x100.txt | sort -u > barcode_A.txt

# For 50x50 grid (2,500 barcodes)
awk '{print substr($1,1,8)}' Spatial_barcode_50x50.txt | sort -u > barcode_B.txt
awk '{print substr($1,9,8)}' Spatial_barcode_50x50.txt | sort -u > barcode_A.txt
```

The `--barcode_whitelist` file is the full spatial barcode file (first column = 16bp BCB+BCA).

### SLURM batch submission

```bash
#!/bin/bash
#SBATCH --job-name=demux
#SBATCH --cpus-per-task=8
#SBATCH --mem=10g
#SBATCH --time=1-00:00:00

patho-dbit-demux \
    --r1_in ${SAMPLE}_R1.fq.gz \
    --r2_in ${SAMPLE}_R2.fq.gz \
    --r1_out ${OUTDIR}/${SAMPLE}_R1.clean.fq \
    --r2_out ${OUTDIR}/${SAMPLE}_R2.clean.fq \
    --tsv_out ${OUTDIR}/${SAMPLE}.barcode.tsv \
    --bc2umi_out ${OUTDIR}/${SAMPLE}.bc2umi.tsv \
    --wb barcode_B.txt --wa barcode_A.txt \
    --barcode_whitelist Spatial_barcode.txt \
    --filter_output --max_name_mismatch --threads 8

pigz -p 8 ${OUTDIR}/${SAMPLE}_R1.clean.fq ${OUTDIR}/${SAMPLE}_R2.clean.fq \
          ${OUTDIR}/${SAMPLE}.barcode.tsv ${OUTDIR}/${SAMPLE}.bc2umi.tsv
```

## Output files

| File | Description |
|------|-------------|
| `R1.clean.fq[.gz]` | R1 reads with original sequence; header updated to `@readID_BCB+BCA_UMI` |
| `R2.clean.fq[.gz]` | R2 reads trimmed after Linker1 (clean cDNA insert); same header as R1 |
| `barcode.tsv[.gz]` | Debug TSV: anchor positions, match status, extraction flags for every read |
| `bc2umi.tsv[.gz]` | Three-column TSV: `read_id`, `barcode` (BCB+BCA, 16bp), `UMI` (10bp). Compatible with IsoEM `anno_file` |

### bc2umi.tsv format

```
A00742:844:H52CCDSXC:1:1101:1344:1000    AAGAGATCATGCCTAA    AATGTCGTAG
A00742:844:H52CCDSXC:1:1101:1398:1000    AGATGTACATCATTCC    TATTGACTAA
```

### barcode.tsv columns

| Column | Description |
|--------|-------------|
| ReadID | Read identifier |
| BCB | Extracted BarcodeB (8bp) |
| BCA | Extracted BarcodeA (8bp) |
| UMI | Extracted UMI (10bp) |
| Full_BC_UMI | BCB+BCA_UMI tag |
| Primer_status | Perfect_match / Fuzzy_match / Missing |
| Linker2_status | Perfect_match / Fuzzy_match / Missing |
| Linker1_status | Perfect_match / Fuzzy_match / Missing |
| Primer_pos | Start:End position of primer in R2 |
| Linker2_pos | Start:End position of Linker2 in R2 |
| Linker1_pos | Start:End position of Linker1 in R2 |
| Trim_pos | Position where R2 cDNA starts (after trimming) |
| Flags | Extraction flags (e.g., Have_L2, BCB_whitelist_rescued, Trim_after_L1) |

## Performance

Benchmarked on MALT_S100 Patho-DBiT dataset (683M read pairs, 35G + 30G gzipped):

| Mode | Time | Output reads |
|------|------|-------------|
| Without `--filter_output` | ~3.5h extraction + ~1h pigz | 683M (all) |
| With `--filter_output` | ~3.5h extraction + ~0.7h pigz | ~510M (~75%) |

Bottleneck is gzip I/O. Writing uncompressed output then compressing with `pigz -p 8` afterward is the fastest approach.

## Downstream pipeline

```
Raw R1 + R2
    |
    v
patho-dbit-demux (this tool)
    |
    +-- R1.clean + R2.clean (paired, BC/UMI in header)
    +-- bc2umi.tsv (for IsoEM)
    |
    v
cutadapt (trim TSO/polyA/polyT, split paired/rescued SE)
    |
    +-- R1.trimmed + R2.trimmed (paired)
    +-- R1.rescued_SE (single-end)
    |
    v
STAR (paired + single-end alignment)
    |
    v
Extract read2tx (merge transcriptome BAMs)
    |
    v
IsoEM (transcript quantification with bc2umi)
```

## License

MIT

## Citation

If you use this tool, please cite the Patho-DBiT method:
> Bai, Z. et al. "Spatially resolved multi-omics of human tissues with subcellular resolution." *Nature* (2024).
