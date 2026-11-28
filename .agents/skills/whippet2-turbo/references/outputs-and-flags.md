# Whippet2-turbo Output Schemas & CLI Reference

## Output Schemas

### `.psi.gz` (14 tab-separated columns)
```text
Gene  Node  Coord  Strand  Type  Psi  CI_Width  CI_Lo,Hi  Total_Reads  Complexity  Entropy  Inc_Paths  Exc_Paths  Edges
```
- Event `Type` codes: `CE`, `AA`, `AD`, `RI`, `AF`, `AL`, `TS`, `TE` (plus `BS` with `--circ`).

### `.diff.gz` (from `whippet-delta.jl`)

**Two-group (`-a`/`-b`) or 2-level contrast (`--test term:A_vs_B`, 20 columns):**
```text
Gene  Node  Coord  Strand  Type  Complexity  Entropy  SampleCnt_A  SampleCnt_B  MeanReads_A  MeanReads_B  Psi_A  Psi_B  DeltaPsi  LogOddsRatio  SE  Dispersion  LRT  Pvalue  FDR
```
- `DeltaPsi = Psi_A - Psi_B`, sharing exact sign with `LogOddsRatio`.

**General GLM mode (continuous covariate or multi-df omnibus test, 18 columns):**
```text
Gene  Node  Coord  Strand  Type  Complexity  Entropy  SampleCnt  MeanReads  MeanPsi  DeltaPsi  LogOddsRatio  SE  Dispersion  LRT  DF  Pvalue  FDR
```

**Legacy mode (`--legacy`, `-a`/`-b` only):**
```text
Gene  Node  Coord  Strand  Type  Complexity  Entropy  SampleCnt_A  SampleCnt_B  MeanReads_A  MeanReads_B  Psi_A  Psi_B  DeltaPsi  Probability
```

## Key CLI Flags

### `whippet-index.jl`
- `--fasta <fa[.gz]>`, `--gtf <gtf[.gz]>`, `-x / --index <prefix>`, `-k / --kmer <9>`
- `--basic-or-ss-only`, `--suppress-low-tsl`
- `--bam <sorted.bam>` (requires `.bai`), `--bam-min-reads <1>`, `--bam-both-novel`

### `whippet-quant.jl`
- `-x / --index <graph.jls>`, `-o / --out <prefix>`, `--batch <manifest.csv|tsv>`
- `--biascorrect`: Fragment GC + 5' hexamer bias correction (recommended)
- `--stranded` (**FR forward only**; do not use for RF reverse-stranded libraries), `--pair-same-strand`
- `--circ`, `--sam` (not compatible with `--batch`), `--force-gz`, `--phred-33` / `--phred-64`
- `-L / --seed-len <18>`, `-M / --seed-try <3>`, `-T / --seed-tol <4>`, `-X / --mismatches <3>`, `-S / --score-min <0.7>`

### `whippet-delta.jl`
- Two-group: `-a <list|glob>` `-b <list|glob>`
- Covariate GLM: `--design <csv|tsv>` `--file-col <file>` `-f / --formula "~ batch + condition"` `--test <term|term:A_vs_B>`
- Filtering & I/O: `-d / --directory <.>`, `-o / --out <./output>`, `-r / --min-reads <5>`, `-s / --min-samples <1>`
- Dispersion options: `--no-shrink`, `--no-stratify-eb`, `--fixed-dispersion <phi>`
- Legacy Beta MC: `--legacy`, `--use-depth`, `-e / --emperical-size <1000>`, `-g / --seed <123456>`
