using Test
using Serialization
using Random
using LinearAlgebra
using Printf
using BufferedStreams
using Libz
using BioSymbols
using BioSequences
using BioAlignments
using GenomicFeatures
using XAM
using FASTX
using FMIndexes
using IntArrays
using IntervalTrees
using Distributions
using DataStructures
using Nullables
using CSV
using DataFrames

# Allow running standalone (`julia --project=.. test/stress_edge_cases.jl`) or included from `runtests.jl`
if !@isdefined(SpliceGraph)
   include("../src/types.jl")
   include("../src/timer.jl")
   include("../src/sgkmer.jl")
   include("../src/fmindex_patch.jl")
   include("../src/bam.jl")
   include("../src/refset.jl")
   include("../src/graph.jl")
   include("../src/bias.jl")
   include("../src/edges.jl")
   include("../src/index.jl")
   include("../src/record.jl")
   include("../src/align.jl")
   include("../src/quant.jl")
   include("../src/reads.jl")
   include("../src/paired.jl")
   include("../src/events.jl")
   include("../src/io.jl")
   include("../src/diff.jl")
   include("../src/diff_glm.jl")
end

const _REPO_ROOT = abspath(joinpath(@__DIR__, ".."))
const _BIN_INDEX = joinpath(_REPO_ROOT, "bin", "whippet-index.jl")
const _BIN_QUANT = joinpath(_REPO_ROOT, "bin", "whippet-quant.jl")
const _BIN_DELTA = joinpath(_REPO_ROOT, "bin", "whippet-delta.jl")

function _write_multimember_gz(path::String, chunks::Vector{String})
   open(path, "w") do raw
      for chunk in chunks
         tmp_path, tmp_io = mktemp()
         zs = ZlibDeflateOutputStream(tmp_io)
         write(zs, chunk)
         close(zs)
         close(tmp_io)
         write(raw, read(tmp_path))
         rm(tmp_path; force=true)
      end
   end
   return path
end

function _rand_dna_str(rng::AbstractRNG, len::Int)
   bases = ('A', 'C', 'G', 'T')
   String([bases[rand(rng, 1:4)] for _ in 1:len])
end

function _make_psi_gz(path::String, rows::Vector{String}; multimember::Bool=false)
   hdr = "Gene\tNode\tCoord\tStrand\tType\tPsi\tCI_Width\tCI_Lo,Hi\tTotal_Reads\tComplexity\tEntropy\tInc_Paths\tExc_Paths\tEdges\n"
   if multimember && length(rows) >= 2
      mid = div(length(rows), 2)
      c1 = hdr * join(rows[1:mid], "\n") * "\n"
      c2 = join(rows[(mid+1):end], "\n") * "\n"
      _write_multimember_gz(path, [c1, c2])
   else
      open(path, "w") do io
         zs = ZlibDeflateOutputStream(io)
         write(zs, hdr)
         for r in rows
            write(zs, r, '\n')
         end
         close(zs)
      end
   end
   return path
end

function _run_cli_capture(script::String, args::Vector{String})
   cmd = `$(Base.julia_cmd()) --project=$_REPO_ROOT $script $args`
   out = IOBuffer()
   err = IOBuffer()
   proc = run(pipeline(ignorestatus(cmd), stdout=out, stderr=err))
   return proc.exitcode, String(take!(out)), String(take!(err))
end

@testset "Whippet2-turbo Adversarial Stress Tests" begin

   # =========================================================================
   # 1. Hostile GTF, FASTA, SpliceGraph, Edges & Single-Gene Indexing
   # =========================================================================
   @testset "1. Index: Hostile GTF/FASTA, Bounds, Microexons & Edge Underflow" begin
      rng = MersenneTwister(101)
      chr1_seq = _rand_dna_str(rng, 2500)
      chr_tiny = "ACGT"       # shorter than k=9
      chr_alln = "N"^300      # all-N contig

      # 1a. Single matching gene must succeed (regression for `num > 1` bug)
      tmpdir = mktempdir()
      try
         fa_single = joinpath(tmpdir, "single.fa")
         open(fa_single, "w") do io
            write(io, ">chr1\n", chr1_seq, "\n")
         end
         gtf_single = IOBuffer(
            "chr1\tT\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n" *
            "chr1\tT\texon\t301\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n"
         )
         ref_single = load_gtf(gtf_single)
         @test length(ref_single) == 1
         lib_single = fasta_to_index(fa_single, ref_single; kmer=9)
         @test length(lib_single.graphs) == 1

         # 1b. Hostile GTF coordinates: 0-based start, inverted start > end, missing IDs, bad strand
         @test_throws ErrorException load_gtf(IOBuffer(
            "chr1\tT\texon\t0\t100\t.\t+\t.\tgene_id \"G0\"; transcript_id \"T0\";\n"
         ))
         @test_throws ErrorException load_gtf(IOBuffer(
            "chr1\tT\texon\t200\t100\t.\t+\t.\tgene_id \"GI\"; transcript_id \"TI\";\n"
         ))
         @test_throws ErrorException load_gtf(IOBuffer(
            "chr1\tT\texon\t10\t50\t.\t+\t.\ttranscript_id \"T_NOG\";\n"
         ))
         @test_throws ErrorException load_gtf(IOBuffer(
            "chr1\tT\texon\t10\t50\t.\t+\t.\tgene_id \"G_NOT\";\n"
         ))
         # Interleaved (non-adjacent) transcript_id fails cleanly with GTF2.2 error
         @test_throws ErrorException load_gtf(IOBuffer(
            "chr1\tT\texon\t10\t50\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n" *
            "chr1\tT\texon\t10\t50\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n" *
            "chr1\tT\texon\t100\t150\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n"
         ))

         # 1c. Exon overhanging chromosome end / past EOF gives clear error (not raw BoundsError)
         fa_bounds = joinpath(tmpdir, "bounds.fa")
         open(fa_bounds, "w") do io
            write(io, ">chr1\n", chr1_seq, "\n")
         end
         for (gname, st, en) in [("G_OVER", 2450, 2600), ("G_PAST", 3000, 3100)]
            ref_oob = load_gtf(IOBuffer(
               "chr1\tT\texon\t$st\t$en\t.\t+\t.\tgene_id \"$gname\"; transcript_id \"T1\";\n"
            ))
            err = try
               fasta_to_index(fa_bounds, ref_oob; kmer=9)
               nothing
            catch e
               e
            end
            @test err isa ErrorException
            @test occursin(gname, sprint(showerror, err))
            @test occursin("chr1", sprint(showerror, err))
         end

         # 1d. First exon shorter than k (microexon 3 bp, 1 bp), abutting 0-bp intron,
         #     1-bp single exon, opposite-strand overlap, CRLF, comments, all-N contig, tiny contig
         gtf_edge_str = join([
            "# header comment",
            "",
            # First exon = 3 bp < k=9! Triggers UInt32 underflow in build_edges if unguarded
            "chr1\tT\texon\t101\t103\t.\t+\t.\tgene_id \"MICRO_FIRST\"; transcript_id \"MF1\";",
            "chr1\tT\texon\t200\t260\t.\t+\t.\tgene_id \"MICRO_FIRST\"; transcript_id \"MF1\";",
            # Internal 1, 2, 3, 5, 9 bp microexons
            "chr1\tT\texon\t300\t360\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t400\t400\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t450\t451\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t500\t502\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t550\t554\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t600\t608\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t700\t780\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI1\";",
            "chr1\tT\texon\t300\t360\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI2\";",
            "chr1\tT\texon\t700\t780\t.\t+\t.\tgene_id \"MICRO_INT\"; transcript_id \"MI2\";",
            # 1-bp single-exon gene
            "chr1\tT\texon\t800\t800\t.\t+\t.\tgene_id \"ONE_BP\"; transcript_id \"OB1\";",
            # Opposite-strand overlapping gene on - strand with short last exon (becomes first node on - strand!)
            "chr1\tT\texon\t300\t360\t.\t-\t.\tgene_id \"OPP_NEG\"; transcript_id \"ON1\";",
            "chr1\tT\texon\t700\t702\t.\t-\t.\tgene_id \"OPP_NEG\"; transcript_id \"ON1\";",
            # Abutting exons (0-bp intron: 901..950 and 951..1000)
            "chr1\tT\texon\t901\t950\t.\t+\t.\tgene_id \"ABUT\"; transcript_id \"AB1\";",
            "chr1\tT\texon\t951\t1000\t.\t+\t.\tgene_id \"ABUT\"; transcript_id \"AB1\";",
            "chr1\tT\texon\t901\t1000\t.\t+\t.\tgene_id \"ABUT\"; transcript_id \"AB2\";",
            # Tiny contig (< k) and all-N contig and GTF-only missing contig
            "chr_tiny\tT\texon\t1\t4\t.\t+\t.\tgene_id \"TINY_G\"; transcript_id \"TG1\";",
            "chr_alln\tT\texon\t10\t120\t.\t+\t.\tgene_id \"ALLN_G\"; transcript_id \"AN1\";",
            "chr_alln\tT\texon\t160\t250\t.\t+\t.\tgene_id \"ALLN_G\"; transcript_id \"AN1\";",
            "chr_missing\tT\texon\t10\t100\t.\t+\t.\tgene_id \"MISS_G\"; transcript_id \"MG1\";",
         ], "\r\n") # CRLF & no trailing newline

         fa_edge = joinpath(tmpdir, "edge.fa")
         open(fa_edge, "w") do io
            write(io, ">chr1\n", chr1_seq, "\n")
            write(io, ">chr_tiny\n", chr_tiny, "\n")
            write(io, ">chr_alln\n", chr_alln, "\n")
            write(io, ">chr_fasta_only\n", _rand_dna_str(rng, 200), "\n")
         end

         ref_edge = load_gtf(IOBuffer(gtf_edge_str))
         @test haskey(ref_edge, "MICRO_FIRST")
         @test haskey(ref_edge, "MICRO_INT")
         @test haskey(ref_edge, "ABUT")
         lib_edge = fasta_to_index(fa_edge, ref_edge; kmer=9)
         @test length(lib_edge.graphs) == 7 # MISS_G skipped because chr_missing not in FASTA

         # 1e. Multi-member concatenated .fa.gz and .gtf.gz
         fa_mm = _write_multimember_gz(joinpath(tmpdir, "mm.fa.gz"), [
            ">chrA\n" * _rand_dna_str(rng, 500) * "\n",
            ">chrB\n" * _rand_dna_str(rng, 500) * "\n",
         ])
         gtf_mm = _write_multimember_gz(joinpath(tmpdir, "mm.gtf.gz"), [
            "chrA\tT\texon\t10\t100\t.\t+\t.\tgene_id \"GA\"; transcript_id \"TA\";\n",
            "chrB\tT\texon\t10\t100\t.\t+\t.\tgene_id \"GB\"; transcript_id \"TB\";\n",
         ])
         fh_mm = ZlibInflateInputStream(open(gtf_mm, "r"), reset_on_end=true)
         ref_mm = load_gtf(fh_mm)
         close(fh_mm)
         @test haskey(ref_mm, "GA") && haskey(ref_mm, "GB")
         lib_mm = fasta_to_index(fa_mm, ref_mm; kmer=9)
         @test length(lib_mm.graphs) == 2
      finally
         rm(tmpdir, recursive=true, force=true)
      end
   end

   # =========================================================================
   # 2. Extreme Topology: TTN-scale Mega-Gene (>300 exons, >500 isoforms)
   # =========================================================================
   @testset "2. Index & Events: TTN-scale Mega-Gene Topology" begin
      rng = MersenneTwister(202)
      n_exons = 320
      n_isos = 510
      exon_len = 60
      intron_len = 40
      step = exon_len + intron_len
      chrom_len = (n_exons + 2) * step
      fa_seq = _rand_dna_str(rng, chrom_len)

      gtf_buf = IOBuffer()
      # Full constitutive backbone isoform
      for e in 1:n_exons
         st = (e - 1) * step + 10
         en = st + exon_len - 1
         write(gtf_buf, "chrTTN\tT\texon\t$st\t$en\t.\t+\t.\tgene_id \"TTN_MEGA\"; transcript_id \"ISO_0\";\n")
      end
      # 509 alternative isoforms skipping subsets of internal exons
      for iso in 1:(n_isos - 1)
         skip1 = 2 + (iso % 150)
         skip2 = 160 + ((iso * 7) % 150)
         for e in 1:n_exons
            (e == skip1 || e == skip2) && continue
            st = (e - 1) * step + 10
            en = st + exon_len - 1
            write(gtf_buf, "chrTTN\tT\texon\t$st\t$en\t.\t+\t.\tgene_id \"TTN_MEGA\"; transcript_id \"ISO_$(iso)\";\n")
         end
      end
      seekstart(gtf_buf)

      tmpdir = mktempdir()
      try
         fa_ttn = joinpath(tmpdir, "ttn.fa")
         open(fa_ttn, "w") do io
            write(io, ">chrTTN\n", fa_seq, "\n")
         end
         ref_ttn = load_gtf(gtf_buf)
         @test length(ref_ttn["TTN_MEGA"].reftx) == n_isos
         t0 = time()
         lib_ttn = fasta_to_index(fa_ttn, ref_ttn; kmer=9)
         elapsed = time() - t0
         @test length(lib_ttn.graphs) == 1
         @test length(lib_ttn.graphs[1].nodelen) == n_exons
         @test length(lib_ttn.graphs[1].annopath) == n_isos
         @test elapsed < 30.0
      finally
         rm(tmpdir, recursive=true, force=true)
      end
   end

   # =========================================================================
   # 3. Hostile BAM Supplemented Indexing (Flags, Extra Contigs, Empty BAM, meanleng==100)
   # =========================================================================
   @testset "3. Index --bam: Hostile BAM Records & Edge Cases" begin
      rng = MersenneTwister(303)
      tmpdir = mktempdir()
      try
         chr1_seq = _rand_dna_str(rng, 1000)
         # Gene has mean length == 100 (exons 101..150 + 251..300 => txlen = 100!)
         # Tests division by zero in `exoncount / (meanleng - 100)`
         gtf_str =
            "chr1\tT\texon\t101\t150\t.\t+\t.\tgene_id \"G100\"; transcript_id \"T100\";\n" *
            "chr1\tT\texon\t251\t300\t.\t+\t.\tgene_id \"G100\"; transcript_id \"T100\";\n" *
            "chr1\tT\texon\t401\t450\t.\t+\t.\tgene_id \"G100\"; transcript_id \"T100\";\n"
         # Also single-isoform exact meanleng == 100 gene
         gtf_str *=
            "chr1\tT\texon\t601\t650\t.\t+\t.\tgene_id \"GEXACT100\"; transcript_id \"TE100\";\n" *
            "chr1\tT\texon\t751\t800\t.\t+\t.\tgene_id \"GEXACT100\"; transcript_id \"TE100\";\n"

         # 3a. Empty header-only BAM
         empty_sam = joinpath(tmpdir, "empty.sam")
         empty_bam = joinpath(tmpdir, "empty.bam")
         open(empty_sam, "w") do io
            write(io, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:ERCC-00002\tLN:500\n")
         end
         run(`samtools view -b $empty_sam -o $empty_bam`)
         run(`samtools index $empty_bam`)
         br_empty = open(BAM.Reader, empty_bam, index=empty_bam * ".bai")
         ref_empty = load_gtf(IOBuffer(gtf_str); usebam=true, bamreader=Nullable(br_empty), bamreads=1)
         close(br_empty)
         @test isempty(ref_empty["G100"].noveldon)
         @test isfinite(ref_empty["GEXACT100"].exonexpr)

         # 3b. Hostile BAM: secondary(0x100), qcfail(0x200), dup(0x400), supp(0x800) spliced reads
         #     plus valid primary spliced read with complex CIGAR (2S15M2D100N3I15M2S) + ERCC contig
         hostile_sam = joinpath(tmpdir, "hostile.sam")
         hostile_bam = joinpath(tmpdir, "hostile.bam")
         seq37 = "A"^37
         qual37 = "I"^37
         seq30 = "A"^30
         qual30 = "I"^30
         open(hostile_sam, "w") do io
            write(io, "@HD\tVN:1.6\tSO:coordinate\n")
            write(io, "@SQ\tSN:chr1\tLN:1000\n")
            write(io, "@SQ\tSN:ERCC-00002\tLN:500\n")
            # Primary valid read with complex CIGAR: start=134, 2S 15M(134..148) 2D(149..150) 80N(151..230 -> donor=150, acc=231) 3I 15M 2S
            # Wait: donor=150 is known, acc=231 is novel!
            for k in 1:2
               write(io, "pri_$k\t0\tchr1\t134\t60\t2S15M2D80N3I15M2S\t*\t0\t0\t$seq37\t$qual37\n")
            end
            # Spurious splice donor=150, acc=210 ONLY in secondary/qcfail/dup/supplementary records!
            write(io, "sec_1\t256\tchr1\t136\t60\t15M59N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "sec_2\t256\tchr1\t136\t60\t15M59N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "qcf_1\t512\tchr1\t136\t60\t15M60N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "qcf_2\t512\tchr1\t136\t60\t15M60N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "dup_1\t1024\tchr1\t136\t60\t15M61N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "dup_2\t1024\tchr1\t136\t60\t15M61N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "sup_1\t2048\tchr1\t136\t60\t15M62N15M\t*\t0\t0\t$seq30\t$qual30\n")
            write(io, "sup_2\t2048\tchr1\t136\t60\t15M62N15M\t*\t0\t0\t$seq30\t$qual30\n")
            # Extra contig not in GTF
            write(io, "ercc_1\t0\tERCC-00002\t10\t60\t30M\t*\t0\t0\t$seq30\t$qual30\n")
         end
         run(`samtools sort $hostile_sam -o $hostile_bam`)
         run(`samtools index $hostile_bam`)
         br_h = open(BAM.Reader, hostile_bam, index=hostile_bam * ".bai")
         ref_h = load_gtf(IOBuffer(gtf_str); usebam=true, bamreader=Nullable(br_h), bamreads=2, bamoneknown=true)
         close(br_h)
         # Valid primary novel acceptor 231 must be found; spurious 210/211/212/213 from filtered flags must NOT be added
         @test 231 in ref_h["G100"].novelacc
         @test !(210 in ref_h["G100"].novelacc)
         @test !(211 in ref_h["G100"].novelacc)
         @test !(212 in ref_h["G100"].novelacc)
         @test !(213 in ref_h["G100"].novelacc)
         @test isfinite(ref_h["GEXACT100"].exonexpr)
      finally
         rm(tmpdir, recursive=true, force=true)
      end
   end

   # =========================================================================
   # 4. Quant: Long Reads (>255 bp), Empty/Tiny/All-N FASTQs, --seed-buf 0,
   #    Multi-Member .fq.gz, Paired MT Determinism, and --batch Manifests
   # =========================================================================
   @testset "4. Quant: Hostile FASTQs, >255bp Reads, Multi-Member GZ, MT & --batch" begin
      rng = MersenneTwister(404)
      tmpdir = mktempdir()
      try
         # Build a realistic small 2-gene index with 600 bp exons so 300 bp reads fit cleanly
         ex1 = _rand_dna_str(rng, 400)
         in1 = _rand_dna_str(rng, 100)
         ex2 = _rand_dna_str(rng, 200)
         in2 = _rand_dna_str(rng, 100)
         ex3 = _rand_dna_str(rng, 400)
         pad = _rand_dna_str(rng, 100)
         g2_ex1 = _rand_dna_str(rng, 400)
         g2_in1 = _rand_dna_str(rng, 100)
         g2_ex2 = _rand_dna_str(rng, 400)
         chrom = pad * ex1 * in1 * ex2 * in2 * ex3 * pad * g2_ex1 * g2_in1 * g2_ex2 * pad

         fa_path = joinpath(tmpdir, "ref.fa")
         gtf_path = joinpath(tmpdir, "ref.gtf")
         idx_pref = joinpath(tmpdir, "nested_idx", "graph")
         open(fa_path, "w") do io
            write(io, ">chr1\n", chrom, "\n")
         end
         open(gtf_path, "w") do io
            write(io, "chr1\tT\texon\t101\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1_INC\";\n")
            write(io, "chr1\tT\texon\t601\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1_INC\";\n")
            write(io, "chr1\tT\texon\t901\t1300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1_INC\";\n")
            write(io, "chr1\tT\texon\t101\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1_EXC\";\n")
            write(io, "chr1\tT\texon\t901\t1300\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1_EXC\";\n")
            write(io, "chr1\tT\texon\t1401\t1800\t.\t+\t.\tgene_id \"G2\"; transcript_id \"G2_T1\";\n")
            write(io, "chr1\tT\texon\t1901\t2300\t.\t+\t.\tgene_id \"G2\"; transcript_id \"G2_T1\";\n")
         end

         # CLI whippet-index.jl into nonexistent nested directory
         rc_idx, _, err_idx = _run_cli_capture(_BIN_INDEX, ["--fasta", fa_path, "--gtf", gtf_path, "-x", idx_pref])
         @test rc_idx == 0
         @test isfile(idx_pref * ".jls")

         # Build in-process FastGraphLib for in-process alignment/quant unit tests (4a-4c)
         lib = open(gtf_path, "r") do gfh
            FastGraphLib(fasta_to_index(fa_path, load_gtf(gfh); kmer=9))
         end

         # 4a. Long reads (>255 bp, e.g. 300 bp MiSeq reads) + short/all-N reads + seed_buf=0
         long_read_seq = ex1[1:300]
         spliced_long_seq = ex1[251:400] * ex2[1:150] # 300 bp spliced read across ex1->ex2
         fq_hostile = joinpath(tmpdir, "hostile.fq")
         open(fq_hostile, "w") do io
            write(io, "@long_body\n", long_read_seq, "\n+\n", "I"^300, "\n")
            write(io, "@long_spliced\n", spliced_long_seq, "\n+\n", "I"^300, "\n")
            write(io, "@tiny_1bp\nA\n+\nI\n")
            write(io, "@tiny_10bp\nACGTACGTAC\n+\nIIIIIIIIII\n")
            write(io, "@all_n\n", "N"^80, "\n+\n", "#"^80, "\n")
            write(io, "@low_qual\n", ex1[1:80], "\n+\n", "#"^80, "\n")
         end
         for sbuf in (5, 0)
            p_test = AlignParam(3, 9, 3, 4, 4, 18, sbuf, 18, 5000, 0.05, 0.7, false, false, true, false, false)
            q_test = GraphLibQuant{SGAlignSingle, DefaultCounter}(lib)
            m_test = MultiMapping{SGAlignSingle, DefaultCounter}()
            b_test = DefaultBiasMod()
            psr = make_fqparser(fq_hostile)
            mapped, tot, rlen = process_reads!(psr, p_test, lib, q_test, m_test, b_test)
            close(psr)
            @test tot == 6
            @test mapped >= 2 # both 300 bp reads must align without UInt8 overflow or OOB!
            @test rlen ≈ 300.0
         end

         # 4b. Multi-member concatenated .fq.gz read completely through BOTH Zlib and fast gzip paths
         r1_str = "@m1\n" * ex1[1:75] * "\n+\n" * "I"^75 * "\n"
         r2_str = "@m2\n" * g2_ex1[1:75] * "\n+\n" * "I"^75 * "\n"
         fq_mm = _write_multimember_gz(joinpath(tmpdir, "mm.fq.gz"), [r1_str, r2_str])
         p_def = AlignParam(false)
         # Direct ZlibInflateInputStream path
         q_z = GraphLibQuant{SGAlignSingle, DefaultCounter}(lib)
         m_z = MultiMapping{SGAlignSingle, DefaultCounter}()
         zs = ZlibInflateInputStream(open(fq_mm, "r"), reset_on_end=true)
         psr_z = FASTQ.Reader(zs, fill_ambiguous=DNA_A)
         mz, tz, _ = process_reads!(psr_z, p_def, lib, q_z, m_z, DefaultBiasMod())
         close(psr_z)
         @test tz == 2 && mz == 2
         # make_fqparser path (uses igzip/pigz if installed, else Zlib)
         q_f = GraphLibQuant{SGAlignSingle, DefaultCounter}(lib)
         m_f = MultiMapping{SGAlignSingle, DefaultCounter}()
         psr_f = make_fqparser(fq_mm)
         mf, tf, _ = process_reads!(psr_f, p_def, lib, q_f, m_f, DefaultBiasMod())
         close(psr_f)
         @test tf == 2 && mf == 2

         # Dash-prefixed .fq.gz filename must not trigger CLI flag injection in igzip/pigz
         fq_dash = _write_multimember_gz(joinpath(tmpdir, "-dash-sample.fq.gz"), [r1_str])
         q_d = GraphLibQuant{SGAlignSingle, DefaultCounter}(lib)
         m_d = MultiMapping{SGAlignSingle, DefaultCounter}()
         psr_d = make_fqparser(fq_dash)
         md, td, _ = process_reads!(psr_d, p_def, lib, q_d, m_d, DefaultBiasMod())
         close(psr_d)
         @test td == 1 && md == 1

         # Issue #79 regression: passed_edges bounds guard when recursive spliced_fwd_extend pops nodes
         sg79 = SpliceGraph{2}(
            CoordInt[1, 11, 21, 31],
            CoordInt[1, 11, 21, 31],
            CoordInt[10, 10, 10, 10],
            EdgeType[EDGETYPE_SL, EDGETYPE_LL, EDGETYPE_LL, EDGETYPE_LS, EDGETYPE_RS],
            SGKmer{2}[SGKmer("AA"), SGKmer("AA"), SGKmer("AA"), SGKmer("AA"), SGKmer("AA")],
            SGKmer{2}[SGKmer("AA"), SGKmer("AA"), SGKmer("AA"), SGKmer("AA"), SGKmer("AA")],
            [BitSet([1,2,3,4])], ["tx79"], ExpectedGC[],
            dna"AAAAAAAAAAACCCCCCCCCGGGGGGGGGGTTTTTTTTTT"
         )
         lib79 = FastGraphLib(GraphLib(
            CoordInt[0], ["g79"], [GeneInfo("g79", "chr0", true)], [40.0],
            SpliceGraph[sg79], IntervalCollection{SGNodeIsExon}(), build_edges(SpliceGraph[sg79], 2),
            FMIndex(twobit_enc(sg79.seq), 4, r=1, program=:SuffixArrays, mmap=true),
            true, 2, false, v"2.0.1"
         ))
         r79_str = "@r79\nAAAAAAAAAACACGCACGCGTTTTTTTTTTGGGGGGGGGG\n+\n" * "!"^40 * "\n"
         r79_rec = FASTQRecord()
         read!(FASTQ.Reader(IOBuffer(r79_str)), r79_rec)
         fill!(r79_rec, 33)
         p79 = AlignParam(10, 2, 2, 4, 0, 5, 1, 5, 1000, 0.05, 0.5, false, false, true, false, false)
         @test ungapped_fwd_extend(p79, lib79, GeneInt(1), 1, r79_rec, 1) isa SGAlignment

         # 4c. Paired-end single-thread vs multi-thread determinism + --biascorrect
         pe_r1 = joinpath(tmpdir, "pe_R1.fq.gz")
         pe_r2 = joinpath(tmpdir, "pe_R2.fq.gz")
         r1_buf = IOBuffer()
         r2_buf = IOBuffer()
         tx_inc = ex1 * ex2 * ex3
         tx_exc = ex1 * ex3
         for i in 1:40
            src = isodd(i) ? tx_inc : tx_exc
            pos = 1 + (i * 11) % (length(src) - 220)
            s1 = src[pos:(pos + 74)]
            s2 = String(reverse_complement(LongSequence{DNAAlphabet{4}}(src[(pos + 120):(pos + 194)])))
            write(r1_buf, "@pair_$i\n", s1, "\n+\n", "I"^75, "\n")
            write(r2_buf, "@pair_$i\n", s2, "\n+\n", "I"^75, "\n")
         end
         _write_multimember_gz(pe_r1, [String(take!(r1_buf))])
         _write_multimember_gz(pe_r2, [String(take!(r2_buf))])

         p_pe = AlignParam(true)
         q_st = GraphLibQuant{SGAlignPaired, JointBiasCounter}(lib)
         m_st = MultiMapping{SGAlignPaired, JointBiasCounter}()
         b_st = JointBiasMod()
         p1a = make_fqparser(pe_r1); p2a = make_fqparser(pe_r2)
         mst, tst, rst = _process_paired_reads!(p1a, p2a, p_pe, lib, q_st, m_st, b_st)
         close(p1a); close(p2a)

         q_mt = GraphLibQuant{SGAlignPaired, JointBiasCounter}(lib)
         m_mt = MultiMapping{SGAlignPaired, JointBiasCounter}()
         b_mt = JointBiasMod()
         p1b = make_fqparser(pe_r1); p2b = make_fqparser(pe_r2)
         mmt, tmt, rmt = _process_paired_reads_mt!(p1b, p2b, p_pe, lib, q_mt, m_mt, b_mt)
         close(p1b); close(p2b)
         @test tst == 40 && tmt == 40
         @test mst == mmt && mst > 30
         @test rst ≈ rmt

         # 4c-ii. Paired-end mismatched R1/R2 read counts (20 vs 10) must not hang or crash in ST or MT
         pe_short_r2 = joinpath(tmpdir, "pe_short_R2.fq.gz")
         r2s_buf = IOBuffer()
         for i in 1:10
            src = isodd(i) ? tx_inc : tx_exc
            pos = 1 + (i * 11) % (length(src) - 220)
            s2 = String(reverse_complement(LongSequence{DNAAlphabet{4}}(src[(pos + 120):(pos + 194)])))
            write(r2s_buf, "@pair_$i\n", s2, "\n+\n", "I"^75, "\n")
         end
         _write_multimember_gz(pe_short_r2, [String(take!(r2s_buf))])
         q_mis = GraphLibQuant{SGAlignPaired, DefaultCounter}(lib)
         m_mis = MultiMapping{SGAlignPaired, DefaultCounter}()
         pm1 = make_fqparser(pe_r1); pm2 = make_fqparser(pe_short_r2)
         _, t_mis, _ = _process_paired_reads_mt!(pm1, pm2, p_pe, lib, q_mis, m_mis, DefaultBiasMod())
         close(pm1); close(pm2)
         @test t_mis == 10

         # 4d. Empty 0-byte FASTQ, all-unmapped FASTQ, and 300bp-read FASTQ end-to-end CLI
         rc_hcli, sam_hcli, err_hcli = _run_cli_capture(_BIN_QUANT, [fq_hostile, "-x", idx_pref * ".jls", "--sam", "-o", joinpath(tmpdir, "hostile_cli_out")])
         @test rc_hcli == 0
         @test isfile(joinpath(tmpdir, "hostile_cli_out.psi.gz"))
         @test occursin("long_body", sam_hcli)
         empty_fq = joinpath(tmpdir, "empty.fq")
         touch(empty_fq)
         rc_e, _, err_e = _run_cli_capture(_BIN_QUANT, [empty_fq, "-x", idx_pref * ".jls", "-o", joinpath(tmpdir, "empty_out")])
         @test rc_e == 0
         @test isfile(joinpath(tmpdir, "empty_out.psi.gz"))

         unmap_fq = joinpath(tmpdir, "unmap.fq")
         open(unmap_fq, "w") do io
            write(io, "@u1\n", "A"^75, "\n+\n", "I"^75, "\n")
         end
         rc_u, _, err_u = _run_cli_capture(_BIN_QUANT, [unmap_fq, "-x", idx_pref * ".jls", "--biascorrect", "-o", joinpath(tmpdir, "unmap_out")])
         @test rc_u == 0
         @test isfile(joinpath(tmpdir, "unmap_out.psi.gz"))

         # 4e. --batch manifest edge cases: UTF-8 BOM, CRLF, mixed 3-col SE / 4-col PE / `-` / `NA`,
         #     nested output dirs, duplicate out_prefix rejection, missing FASTQ upfront rejection
         man_ok = joinpath(tmpdir, "manifest_bom.csv")
         open(man_ok, "w") do io
            write(io, "\ufeffsample,r1,r2,out_prefix\r\n")
            write(io, "\"s1_se\",$(fq_mm),-,$(joinpath(tmpdir, "b_out", "sub1", "s1"))\r\n")
            write(io, "s2_pe,$(pe_r1),$(pe_r2),$(joinpath(tmpdir, "b_out", "sub2", "s2"))\r\n")
            write(io, "s3_3col,$(fq_mm),$(joinpath(tmpdir, "b_out", "sub3", "s3"))\r\n")
         end
         rc_b, _, err_b = _run_cli_capture(_BIN_QUANT, ["--batch", man_ok, "-x", idx_pref * ".jls"])
         @test rc_b == 0
         @test isfile(joinpath(tmpdir, "b_out", "sub1", "s1.psi.gz"))
         @test isfile(joinpath(tmpdir, "b_out", "sub2", "s2.psi.gz"))
         @test isfile(joinpath(tmpdir, "b_out", "sub3", "s3.psi.gz"))

         # Duplicate out_prefix must fail upfront BEFORE running any sample
         man_dup = joinpath(tmpdir, "manifest_dup.csv")
         open(man_dup, "w") do io
            write(io, "sample,r1,r2,out_prefix\n")
            write(io, "s1,$(fq_mm),-,$(joinpath(tmpdir, "dup_out"))\n")
            write(io, "s2,$(fq_mm),-,$(joinpath(tmpdir, "dup_out"))\n")
         end
         rc_dup, _, err_dup = _run_cli_capture(_BIN_QUANT, ["--batch", man_dup, "-x", idx_pref * ".jls"])
         @test rc_dup != 0
         @test occursin("Duplicate", err_dup) || occursin("duplicate", err_dup)

         # Missing FASTQ in row 2 must fail upfront BEFORE quantifying row 1
         man_miss = joinpath(tmpdir, "manifest_miss.csv")
         miss_row1_out = joinpath(tmpdir, "should_not_exist")
         open(man_miss, "w") do io
            write(io, "sample,r1,r2,out_prefix\n")
            write(io, "s1,$(fq_mm),-,$(miss_row1_out)\n")
            write(io, "s2,$(joinpath(tmpdir, "does_not_exist.fq.gz")),-,$(joinpath(tmpdir, "row2_out"))\n")
         end
         rc_miss, _, err_miss = _run_cli_capture(_BIN_QUANT, ["--batch", man_miss, "-x", idx_pref * ".jls"])
         @test rc_miss != 0
         @test !isfile(miss_row1_out * ".psi.gz")
      finally
         rm(tmpdir, recursive=true, force=true)
      end
   end

   # =========================================================================
   # 5. Delta GLM: Hostile Designs, BOM/CRLF, Ill-Scaled Covariates, Collinearity,
   #    Multi-Member .psi.gz, Edge Counts, Invalid Params
   # =========================================================================
   @testset "5. Delta GLM: Messy Tables, Ill-Scaled Covariates, Collinearity & Edge Cases" begin
      tmpdir = mktempdir()
      try
         # 5a. Multi-member .psi.gz files + ill-scaled continuous covariates (1e9 + {1..6} and 1e-6 * {1..6})
         #     + 3-level factor + empty interaction cell + UTF-8 BOM + CRLF + whitespace headers
         psi_rows_list = [
            ["G1\t2\tchr1:10-20\t+\tCE\t0.15\t0.1\t0.1,0.2\t100.0\tK1\t0.6\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
            ["G1\t2\tchr1:10-20\t+\tCE\t0.20\t0.1\t0.1,0.3\t100.0\tK1\t0.7\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
            ["G1\t2\tchr1:10-20\t+\tCE\t0.45\t0.1\t0.4,0.5\t100.0\tK1\t0.9\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
            ["G1\t2\tchr1:10-20\t+\tCE\t0.55\t0.1\t0.5,0.6\t100.0\tK1\t0.9\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
            ["G1\t2\tchr1:10-20\t+\tCE\t0.80\t0.1\t0.7,0.9\t100.0\tK1\t0.7\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
            ["G1\t2\tchr1:10-20\t+\tCE\t0.88\t0.1\t0.8,0.9\t100.0\tK1\t0.5\t1\t1\t1-2:50",
             "G2\t2\tchr1:30-40\t+\tCE\t0.0\t0.0\t0.0,0.0\t100.0\tK0\t0.0\t1\t1\t1-2:0",
             "G3\t2\tchr1:50-60\t+\tCE\t1.0\t0.0\t1.0,1.0\t100.0\tK0\t0.0\t1\t1\t1-2:100"],
         ]
         for i in 1:6
            _make_psi_gz(joinpath(tmpdir, "s$i.psi.gz"), psi_rows_list[i]; multimember=true)
         end

         # UTF-8 BOM + CRLF + quoted field with comma + 3-level factor + ill-scaled continuous covariates
         design_bom = joinpath(tmpdir, "design_bom.csv")
         open(design_bom, "w") do io
            write(io, "\ufeffsample,file,condition,batch,x_raw,x_big,x_tiny,confound,note\r\n")
            write(io, "s1,s1.psi.gz,ctrl,B1,1.0,1000000001.0,1e-6,B1,\"ctrl, rep 1\"\r\n")
            write(io, "s2,s2.psi.gz,ctrl,B1,2.0,1000000002.0,2e-6,B1,\"ctrl, rep 2\"\r\n")
            write(io, "s3,s3.psi.gz,mid,B1,3.0,1000000003.0,3e-6,B1,\"mid, rep 1\"\r\n")
            write(io, "s4,s4.psi.gz,mid,B2,4.0,1000000004.0,4e-6,B2,\"mid, rep 2\"\r\n")
            write(io, "s5,s5.psi.gz,trt,B2,5.0,1000000005.0,5e-6,B2,\"trt, rep 1\"\r\n")
            write(io, "s6,s6.psi.gz,trt,B2,6.0,1000000006.0,6e-6,B2,\"trt, rep 2\"\r\n")
            write(io, "\r\n")
         end

         # Multi-member .psi.gz must read all 3 events (not truncate after member 1)
         d_raw  = build_design_from_table(design_bom, "~ x_raw"; test_spec="x_raw", dir=tmpdir)
         d_big  = build_design_from_table(design_bom, "~ x_big"; test_spec="x_big", dir=tmpdir)
         d_tiny = build_design_from_table(design_bom, "~ x_tiny"; test_spec="x_tiny", dir=tmpdir)

         evs_raw, res_raw, _   = process_psi_files_glm(joinpath(tmpdir, "r_raw.diff.gz"),  d_raw;  fixed_phi=0.02)
         _,       res_big, _   = process_psi_files_glm(joinpath(tmpdir, "r_big.diff.gz"),  d_big;  fixed_phi=0.02)
         _,       res_tiny, _  = process_psi_files_glm(joinpath(tmpdir, "r_tiny.diff.gz"), d_tiny; fixed_phi=0.02)

         @test length(evs_raw) == 3 # G1, G2, G3 across both gzip members
         @test res_raw[1].tested && res_big[1].tested && res_tiny[1].tested
         @test isfinite(res_big[1].log_odds) && isfinite(res_big[1].se) && res_big[1].se > 0.0
         @test isfinite(res_tiny[1].log_odds) && isfinite(res_tiny[1].se) && res_tiny[1].se > 0.0
         # Affine shift (x_big = 1e9 + x_raw) must preserve log_odds, SE, LRT, pvalue
         @test isapprox(res_big[1].log_odds, res_raw[1].log_odds, rtol=1e-2)
         @test isapprox(res_big[1].se, res_raw[1].se, rtol=1e-2)
         @test isapprox(res_big[1].lrt, res_raw[1].lrt, rtol=1e-2)
         # Rescaling (x_tiny = 1e-6 * x_raw) must scale log_odds and SE by 1e6 and preserve LRT!
         @test isapprox(res_tiny[1].log_odds * 1e-6, res_raw[1].log_odds, rtol=1e-2)
         @test isapprox(res_tiny[1].se * 1e-6, res_raw[1].se, rtol=1e-2)
         @test isapprox(res_tiny[1].lrt, res_raw[1].lrt, rtol=1e-2)

         # 5b. 3-level factor omnibus test (df=2) + specific 2-level contrast (`condition:trt_vs_ctrl`)
         d_3lvl = build_design_from_table(design_bom, "~ condition"; test_spec="condition", dir=tmpdir)
         @test !d_3lvl.is_two_group && length(d_3lvl.test_cols) == 2
         _, res_3lvl, _ = process_psi_files_glm(joinpath(tmpdir, "r_3lvl.diff.gz"), d_3lvl; fixed_phi=0.02)
         @test res_3lvl[1].tested && res_3lvl[1].df == 2 && res_3lvl[1].pvalue < 1e-3

         d_con = build_design_from_table(design_bom, "~ condition"; test_spec="condition:trt_vs_ctrl", dir=tmpdir)
         @test d_con.is_two_group && d_con.group_a_label == "trt" && d_con.group_b_label == "ctrl"
         _, res_con, _ = process_psi_files_glm(joinpath(tmpdir, "r_con.diff.gz"), d_con; fixed_phi=0.02)
         @test res_con[1].tested && res_con[1].delta_psi > 0.60

         # 5c. Interaction with empty cells (`~ batch * condition`: ctrl only in B1, trt only in B2)
         #     Must NOT panic; unidentifiable interaction columns drop cleanly
         d_int = build_design_from_table(design_bom, "~ batch * condition"; test_spec="batch:condition", dir=tmpdir)
         _, res_int, _ = process_psi_files_glm(joinpath(tmpdir, "r_int.diff.gz"), d_int; fixed_phi=0.02)
         @test all(r -> !r.tested, res_int) # interaction is completely unidentifiable here -> safely skipped

         # 5d. Complete confounding (`~ batch + confound` where confound == batch)
         d_conf = build_design_from_table(design_bom, "~ batch + confound"; test_spec="confound", dir=tmpdir)
         _, res_conf, _ = process_psi_files_glm(joinpath(tmpdir, "r_conf.diff.gz"), d_conf; fixed_phi=0.02)
         @test all(r -> !r.tested, res_conf)

         # 5e. Unreplicated N=1 vs N=1 + min_samp=0 safety + zero testable events
         d_n1 = build_two_group_design([joinpath(tmpdir, "s5.psi.gz")], [joinpath(tmpdir, "s1.psi.gz")])
         evs_n1, res_n1, _ = process_psi_files_glm(joinpath(tmpdir, "r_n1.diff.gz"), d_n1; min_samp=0)
         @test length(evs_n1) == 3 && res_n1[1].tested && isfinite(res_n1[1].pvalue)

         evs_zero, res_zero, fdr_zero = process_psi_files_glm(joinpath(tmpdir, "r_zero.diff.gz"), d_n1; min_reads=99999)
         @test isempty(evs_zero) && isempty(res_zero) && isempty(fdr_zero)

         # 5f. Invalid design / contrast / fixed_phi / mismatched PSI events fail cleanly
         @test_throws ErrorException build_design_from_table(design_bom, "~ nonexistent"; dir=tmpdir)
         @test_throws ErrorException build_design_from_table(design_bom, "~ condition"; test_spec="condition:nope_vs_ctrl", dir=tmpdir)
         @test_throws ErrorException build_design_from_table(design_bom, "~ condition"; test_spec="bogus_term", dir=tmpdir)
         @test_throws ErrorException fit_glm_cohort(evs_raw, d_raw; fixed_phi=1.0)
         @test_throws ErrorException fit_glm_cohort(evs_raw, d_raw; fixed_phi=1.5)
         @test_throws ErrorException fit_glm_cohort(evs_raw, d_raw; fixed_phi=NaN)

         # Mismatched event order across .psi.gz files
         _make_psi_gz(joinpath(tmpdir, "mismatch.psi.gz"), [
            "G_OTHER\t9\tchr1:10-20\t+\tCE\t0.5\t0.1\t0.4,0.6\t100.0\tK1\t0.8\t1\t1\t1-2:50"
         ])
         d_mm = build_two_group_design([joinpath(tmpdir, "s1.psi.gz")], [joinpath(tmpdir, "mismatch.psi.gz")])
         @test_throws ErrorException read_psi_cohort(d_mm)

         # CLI whippet-delta.jl: invalid --fixed-dispersion rejected & nested output dir auto-created
         rc_fp, _, err_fp = _run_cli_capture(_BIN_DELTA, [
            "--design", design_bom, "--formula", "~ x_raw", "-d", tmpdir,
            "--fixed-dispersion", "1.5", "-o", joinpath(tmpdir, "bad_phi")
         ])
         @test rc_fp != 0

         nested_out = joinpath(tmpdir, "deep", "nested", "delta_out")
         rc_nd, _, err_nd = _run_cli_capture(_BIN_DELTA, [
            "--design", design_bom, "--formula", "~ condition", "--test", "condition:trt_vs_ctrl",
            "-d", tmpdir, "-o", nested_out
         ])
         @test rc_nd == 0
         @test isfile(nested_out * ".diff.gz")
      finally
         rm(tmpdir, recursive=true, force=true)
      end
   end
end
