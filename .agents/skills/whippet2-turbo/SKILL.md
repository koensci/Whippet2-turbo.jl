---
name: whippet2-turbo
description: >-
  Use this skill when running Whippet2-turbo (`whippet-index.jl`,
  `whippet-quant.jl`, `whippet-delta.jl`) in Julia 1.9 for `.jls`
  Contiguous Splice Graph indexing, multithreaded `--batch` splicing
  quantification, or covariate-aware Beta-Binomial GLM differential splicing.
---

# Whippet2-turbo Workflow (Julia 1.9)

**Whippet2-turbo** (`v2.0.0-turbo`, `whippet2` branch) is a multithreaded, bug-fixed Julia 1.9 fork of the unreleased `whippet2-julia19-dev` codebase, upgrading `whippet-delta.jl` to a covariate-aware Beta-Binomial GLM with Spliced vs. Tandem UTR (`TS`/`TE`) stratified Empirical Bayes dispersion shrinkage.

## When to Use Whippet2-turbo vs. Langur

- **Use Whippet2-turbo when:** You need a Julia 1.9 Whippet workflow, pre-aligned BAM input to `whippet-quant.jl`, reuse of existing `whippet2-julia19-dev` (Julia 1.9) `.jls` indexes, or a modernized Julia baseline.
- **Prefer [Langur](https://github.com/koensci/langur) when:** Starting new bulk FASTQ analyses—especially for **reverse-stranded (RF / TruSeq dUTP)** libraries, lower peak RAM (~1.4 GB vs. ~9–10 GB), gapped/indel/microexon sensitivity, genomic decoy screening, or complex-event `Inf_Var` propagation.

## 1. Build a Julia 1.9 `.jls` Index (`whippet-index.jl`)

> **Important:** Legacy `Whippet.jl` v1.6 (Julia 1.6) `.jls` indexes are **not** compatible with Whippet2-turbo (`minversion = v"1.7"` and Julia serialization changes). Always build a fresh Julia 1.9 `.jls` index (~29 s on GRCh38) unless the existing `.jls` file was specifically built with Julia 1.9 `whippet2-julia19-dev`.

Invoke Julia 1.9 with multithreading (`-t auto` or `-t 16`):

```bash
julia -t auto bin/whippet-index.jl \
  --fasta genome.fa \
  --gtf annotations.gtf \
  -x index/graph

# Optional: GENCODE basic transcripts + BAM novel splice-site supplementation
julia -t auto bin/whippet-index.jl \
  --fasta genome.fa \
  --gtf gencode.gtf.gz \
  --basic-or-ss-only \
  --bam discovery.sorted.bam \
  --bam-min-reads 3 \
  -x index/graph_bam
```

Writes `<prefix>.jls`, `<prefix>.exons.tsv.gz`, and `<prefix>.paths.tsv.gz`.

## 2. Quantify Samples (`whippet-quant.jl`)

Always use `--batch` for multi-sample cohorts so the `.jls` index is deserialized once (flat ~9–10 GB RAM), and pass `--biascorrect`.

### Strandness Warning (Critical)

- **Unstranded:** omit `--stranded`.
- **Forward-stranded (FR, R1 sense):** pass `--stranded`.
- **Reverse-stranded (RF / Illumina TruSeq dUTP):** Whippet2-turbo **does NOT support `--stranded-reverse`**. Do **not** pass `--stranded` on RF libraries (it will discard sense reads). Run unstranded or switch to `langur quant --stranded-reverse`.

### Batch Manifest & Execution

Create a 4-column CSV/TSV manifest (`sample,r1,r2,out_prefix`, or 3 columns `sample,r1,out_prefix` for single-end):

```csv
sample,r1,r2,out_prefix
S1,/path/to/S1_1.fastq.gz,/path/to/S1_2.fastq.gz,/path/to/whippet_output/S1.output
S2,/path/to/S2_1.fastq.gz,/path/to/S2_2.fastq.gz,/path/to/whippet_output/S2.output
```

```bash
julia -t 16 bin/whippet-quant.jl \
  -x index/graph.jls \
  --batch manifest.csv \
  --biascorrect
```

Single-sample mode:
```bash
julia -t 16 bin/whippet-quant.jl \
  -x index/graph.jls \
  --biascorrect \
  -o results/sample1 \
  sample1_R1.fastq.gz sample1_R2.fastq.gz
```

Writes `<out_prefix>.psi.gz`, `.jnc.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, and `.map.gz`.

## 3. Differential Splicing (`whippet-delta.jl`)

Default mode runs the multithreaded covariate-aware Beta-Binomial GLM with Spliced vs. `TS`/`TE` stratified EB priors (`--legacy` reproduces original pooled Beta Monte Carlo for `-a`/`-b` only).

```bash
# Two-group comparison (DeltaPsi = Psi_A - Psi_B)
julia -t 16 bin/whippet-delta.jl \
  -a treated_1.psi.gz,treated_2.psi.gz,treated_3.psi.gz \
  -b ctrl_1.psi.gz,ctrl_2.psi.gz,ctrl_3.psi.gz \
  -r 5 -s 2 \
  -o results/treated_vs_ctrl

# Multivariable covariate GLM
julia -t 16 bin/whippet-delta.jl \
  --design design.tsv \
  --file-col file \
  --formula "~ batch + donor + condition" \
  --test condition:treated_vs_ctrl \
  -r 5 -s 2 \
  -o results/treated_vs_ctrl_adj
```

## 4. Compatibility & Validation Rules

1. **Rebuild legacy Whippet v1.6 indexes:** `.jls` files from `Whippet.jl` v1.6 (Julia 1.6) will fail `checkversion` (`minversion = v"1.7"`); always rebuild with `whippet-index.jl`.
2. **Never mix `.psi.gz` outputs** from Whippet2-turbo (`v2.0.0-turbo`) with unpatched upstream `Whippet.jl` or older `v2.0.0-fork.1`–`fork.2` in `whippet-delta.jl` (upstream `--biascorrect` and `TS` PSI reversal bugs were fixed in `v2.0.0-turbo`).
3. **Verify outputs** with `gzip -t <out>.psi.gz` before removing raw FASTQs.
4. **Filter event types** to `CE`, `AA`, `AD`, `RI`, `AF`, `AL` when excluding tandem UTR (`TS`/`TE`) ends.

## Detailed Reference

For full CLI flags and output column schemas (`.psi.gz`, `.diff.gz` contrast/GLM/legacy), read [references/outputs-and-flags.md](./references/outputs-and-flags.md).
