# Tamarin 0.1.0

Tamarin is a read mapper written from scratch for this task: paired-end
Illumina reads and single-end long reads (ONT, PacBio HiFi) against one
reference, SAM output. One C++17 source file (`src/main.cpp`), no dependencies
beyond the C++ standard library and pthreads. CPU only; nothing runs on a GPU.

```
mapper/build.sh                      # g++ -O3 -march=x86-64-v2 -std=c++17 -pthread -> mapper/bin/tamarin
mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
```

`run.sh` calls `build.sh` itself if the binary is missing, and retries once
with the DP-only aligner (`--nosplit`) should the first attempt exit non-zero
(a safety net; it never triggered in my tests). The binary reads the
manifest, picks the mode from `tech` (`illumina` -> paired short-read mode,
anything else -> long-read mode with `ont` or `hifi` parameters), builds the
index in memory and writes the SAM file. gzip input is decompressed by a child
`python3 -c` process per file (zlib module, streamed through a pipe), because
zlib headers are not available to C++; plain FASTQ is read directly.

## Algorithm

### Reference and index

* The contigs are concatenated with 6144 padding positions between them, kept
  as one byte per base (for the DP) and 2-bit packed (for bit-parallel
  comparison).
* Index: (w,k)-minimizers of the canonical k-mer under an integer mix hash
  (a bijection on 2k bits; when 2k bits do not fit beside the position it is
  truncated, and the rare collisions only add hits that verification or
  chaining rejects). Illumina k=19 w=6, ONT k=15 w=10, HiFi k=19 w=12. Every
  entry is one
  64-bit word `hash | position | strand`. Entries are partitioned by the top
  hash bits (parallel counting scatter), every partition is sorted in parallel,
  and a bucket-offset table over the top hash bits gives O(1) lookup with a
  short scan or binary search inside the bucket. Minimizers are computed in
  parallel over 1 Mb chunks; each chunk emits exactly the minimizers whose
  position it owns, so no deduplication is needed. Building takes about 1.2 s
  for a 150 Mb genome on 8 threads.

### Short reads (paired)

1. **Seeding.** Minimizers of each read are looked up (with software
   prefetch). Seeds are sorted by occurrence count. All seeds with at most 16
   occurrences are used, further seeds while the hit total stays under 3000,
   and in any case the 8 rarest (occurrence <= 5000, total <= 10000 hits).
2. **Clustering.** Hits become (strand, diagonal) keys, are radix-sorted and
   grouped into clusters of nearby diagonals (indels shift the diagonal by a
   few bases). A cluster remembers its seed count and its diagonal range.
3. **Pair-aware ordering.** Before any base-level work, the clusters of the two
   mates are swept against each other: a cluster that has a cluster of the mate
   on the opposite strand inside the insert-size window is marked. Marked
   clusters are verified first, then the rest by seed count (budget 600
   clusters, 160 unmarked). Seed count is *not* used to discard clusters: with a
   divergent donor the true locus often keeps a single seed while a paralog
   keeps many.
4. **Verification.** Each cluster is scored without gaps by XOR/popcount on the
   2-bit packed read and reference: local score with match +1 and a mismatch
   penalty of 1 to 4 that depends on the base quality (Kadane scan over the
   mismatch positions, so clipped ends cost nothing). Indels are frequent in
   this benchmark (a fifth of the 100 bp dev reads carry one), so a clipped
   end (>= 8 bases) triggers a gapped refinement:
   * a popcount test looks for a diagonal shifted by up to 10 bases on which
     the 24 bases of the clipped tail next to the aligned part match
     (<= 25 % mismatches; only the adjacent part, because a second indel may
     follow further out);
   * if exactly one end has such a shift, an exact **single-gap split
     alignment** is computed in O(read length): best prefix on diagonal D1 plus
     best suffix on diagonal D2 minus the affine gap penalty (gap open 6,
     extend 1), local at both outer ends, same scoring as the DP;
   * a **banded affine-gap local DP with traceback** is run instead when both
     ends shift, when the split leaves another clipped end or mismatches
     crowding around the gap (a second indel), or when the seeds sit on
     several diagonals that no single shift explains.
   Refinement runs in cluster order (pair-marked, then seed count) under a
   work budget. Candidates closer than a third of the read length on the same
   strand are merged.
5. **Insert size.** Estimated once from the first 2048 pairs (median and MAD of
   pairs whose mates both map uniquely); proper pairs are FR within
   median +- max(6 sd, 40).
6. **Pairing and rescue.** All candidate pairs inside the window are scored as
   s1 + s2 - min(15, z^2/2). For the best candidates of one mate that lack a
   good partner, the other mate is searched in the window directly: an 11-mer
   hash of the mate votes for diagonals in the window, the best diagonal is
   verified like any other candidate. This recovers mates without usable
   seeds (too divergent or too repetitive). A pair is reported as proper when
   it beats the best two unpaired placements minus 17.
7. **MAPQ.** For each mate, every alternative placement i gets the best total
   it can reach, T_i (its best proper pair, or unpaired with the best
   placement of the mate minus the penalty). MAPQ = -10 log10(1 - P) with
   P = exp(lambda S_best) / sum_i exp(lambda T_i), capped at 60. Two equal
   placements therefore give MAPQ 3, three give 2, many give 0; a repeat copy
   that is anchored by a unique mate keeps a high MAPQ. lambda = 1.2 per score
   point (one high-quality mismatch = 5 points = a likelihood ratio of about
   1/400, which is what a mismatch rate near 1 % implies). A softer lambda
   (0.6) mixed reads that are best by one mismatch among many alternatives
   (90 % right) with true ties (50 % or less) in the same low MAPQ bins and cost
   up to 0.007 F1 on my repeat-rich simulations. MAPQ is capped at 25 when both
   mates had most seeds skipped as repetitive or had their candidate lists
   truncated, at 20 for such reads without a pair, and at 10 for a pair of two
   poor alignments (score below half the read length).
8. **Output.** The alignment is reported end to end: clipped ends are
   extended along the diagonal (soft clips only where the read hangs over a
   contig end), because the read comes from one locus. CIGARs of gapped
   alignments come from the split position or the DP traceback. SEQ and QUAL
   are written as `*`.

### Long reads

1. Minimizers of the read are looked up (with prefetch); seeds with at most 32
   occurrences are used (more if the read has too few such seeds). An anchor
   budget is enforced rarest-seed-first, ties spread over the read.
2. Anchors (strand, reference position, read position) are sorted and chained
   with a dynamic program: score = previous + min(gap, k) - gap cost
   (linear in the diagonal shift plus a log term), look-back 64 anchors, gap
   <= 5 kb, diagonal shift <= 500. Chains are extracted best-first with
   used-anchor marking.
3. If the best chain looks weak (covers < 70 % of the read, reference and read
   spans disagree, or very low score), a second pass uses seeds up to 1500
   occurrences (60k anchor budget) and look-back 200.
4. The primary chain is the best one; the runner-up is the best other chain
   that overlaps it on the read. MAPQ = min(60, 250 (1 - s2/s1)), scaled down
   for short chains, low read coverage and low anchor density.
5. The reported interval is the chain extended to both read ends. **The CIGAR
   is derived from the chain anchors** (M runs between anchors about 100 bases
   apart, I/D for the diagonal shift between them); there is no base-level
   alignment of long reads. If the chain is inconsistent (tandem repeats), the
   read is projected along the median diagonal. SEQ and QUAL are `*`.

### Threads

Two reader threads feed batches of raw FASTQ text from the decompressor pipes;
`threads` workers parse, map and format; output order is arbitrary. Index
construction uses the same thread count.

## Development measurements (8 threads, this machine)

Only `dev/mini` is real benchmark data. The other sets are my own simulations
(`tools/sim.py`, `tools/gen_genome.py`, kept outside `mapper/`): a donor with
SNPs and small indels, reads with quality-dependent errors; the "big" genome
is synthetic (150 Mb, 12 contigs, 75 % diverged repeat copies, segmental
duplications, satellites). They were used to check speed, memory and the
behaviour in repeats, and say nothing certain about the hidden sets.

| set | reads | wall | F1 | precision | recall | wrong at MAPQ>=30 |
|---|---|---|---|---|---|---|
| dev/mini (yeast, 2x100) | 300k pairs | 0.65 s | 0.9792 | 0.9922 | 0.9666 | 1e-5 |
| yeast, donor 3 % away, 2x150 (sim) | 150k pairs | 0.6 s | 0.9810 | 0.9995 | 0.9632 | 6e-5 |
| big, 2x100 (sim) | 600k pairs | 7.8 s | 0.9837 | 0.9967 | 0.9710 | 1e-5 |
| big, donor 3 % away, 2x150 (sim) | 400k pairs | 7.1 s | 0.9854 | 0.9958 | 0.9752 | 1e-4 |
| frag: 144 Mb in 1,900 contigs, indel-rich donor, 2x150 (sim) | 300k pairs | 4.9 s | 0.9848 | 0.9960 | 0.9738 | 3e-5 |
| mz: 150 Mb, one contig, 72 % young high-copy repeats, 2x100 (sim) | 300k pairs | 9.6 s | 0.9738 | 0.9939 | 0.9544 | 0 |
| sat: 30 Mb, 40 % satellite arrays + 1,200-copy young repeat, 2x150 (sim) | 200k pairs | 4.7 s | 0.9200 | 0.9680 | 0.8765 | 4e-4 |
| big, 2x100, reads x6 (timing only) | 3.6M pairs | 44 s, 0.9 GB RSS | - | - | - | - |
| yeast ONT 5x (sim) | 4.9k | 0.5 s | 0.9992 | 0.9992 | 0.9992 | 0 |
| yeast HiFi 5x (sim) | 4.9k | 0.5 s | 0.9991 | 1.0 | 0.9982 | 0 |
| big ONT 1.5x (sim) | 18k | 2.8 s | 0.9997 | 0.9997 | 0.9997 | 0 |
| big HiFi 1.5x (sim) | 18k | 2.7 s | 0.9999 | 0.9999 | 0.9999 | 0 |
| frag ONT 1x (sim) | 11.7k | 2.0 s | 0.9998 | 0.9999 | 0.9997 | 0 |
| sat ONT 3x (sim) | 7.2k | 2.9 s | 0.9851 | 0.9982 | 0.9723 | 0 |
| sat HiFi 3x (sim) | 7.2k | 2.0 s | 0.9883 | 0.9999 | 0.9770 | 0 |
| big ONT, reads x3 (timing only) | 54k | 6.4 s, 0.8 GB RSS | - | - | - | - |

The remaining errors on dev are reads from repeats: fewer than 200 of
600,000 reads are wrong at MAPQ >= 4; the rest of the loss sits in MAPQ 0 to 3
(two or more placements with the same score), where the choice is a coin flip.

Index construction for the 150 Mb genome takes 1.2 s of those times.
Exhaustive settings (all seeds, all candidates, 10x the time), measured at an
earlier stage with lambda 0.6, reached F1 0.9826 and 0.9858 on the two big
short-read sets against 0.9823 and 0.9843 for the defaults of that stage, so
the default budgets leave about 0.001 on the table there. Roughly half of the reads that differ between the
two settings are ties that simply fall the other way.

Not measured: real insect, human and maize references (none available
offline here), and any comparison against the other mappers.

## Commands run

```
sh mapper/build.sh
mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
python3 -c "import sys; sys.path.insert(0, '.'); import score; print(score.score_run('dev/mini', 'work/out.sam', 'dev/mini', 0))"
# simulated test sets (development only)
python3 tools/sim.py ../dev/mini/ref.fa sim/ont  --tech ont  --depth 5
python3 tools/sim.py ../dev/mini/ref.fa sim/hifi --tech hifi --depth 5
python3 tools/sim.py ../dev/mini/ref.fa sim/div3 --tech illumina --snp 0.027 --indel 0.003 --n 150000 --len 150
python3 tools/gen_genome.py sim/big/ref.fa 150e6 12 0.75      # synthetic 150 Mb genome, 75 % repeats
python3 tools/sim.py sim/big/ref.fa sim/big    --tech illumina --snp 0.002 --indel 0.0003 --n 600000 --len 100
python3 tools/sim.py sim/big/ref.fa sim/bigdiv --tech illumina --snp 0.027 --indel 0.003 --n 400000 --len 150
python3 tools/sim.py sim/big/ref.fa sim/bigont --tech ont  --depth 1.5 --snp 0.003 --indel 0.0005
python3 tools/sim.py sim/big/ref.fa sim/bighifi --tech hifi --depth 1.5 --snp 0.003 --indel 0.0005
python3 tools/gen_genome.py sim/frag/ref.fa 144e6 1900 0.5 11  # 1,900 contigs
python3 tools/sim.py sim/frag/ref.fa sim/frag --tech illumina --snp 0.004 --indel 0.002 --n 300000 --len 150
python3 tools/sim.py sim/frag/ref.fa sim/fragont --tech ont --depth 1.0 --snp 0.004 --indel 0.002
# sat: 30 Mb genome with 40 % satellite arrays (inline numpy script), then tools/sim.py for illumina, ont, hifi
# mz: 150 Mb single contig, 12 young repeat families with sub-families, 72 % of the genome (inline numpy script)
python3 tools/sim.py sim/mz/ref.fa sim/mz --tech illumina --snp 0.003 --indel 0.0012 --n 300000 --len 100
mapper/bin/tamarin ... --lambda 60|80|100|130|170   # MAPQ temperature sweep (value / 100)
tools/ev.py <truth.tsv> <out.sam> <minq> <n>   # accuracy per MAPQ bin, examples of wrong reads
mapper/bin/tamarin ... --dbg r<N>              # trace seeds, clusters and candidates of one pair
tools/run.sh <simdir> <tag> [options]     # runs the binary, scores with score.py
perf record / perf report                 # profiling
```

## References

No code was taken from other mappers. Ideas that are common knowledge in the
field and shaped the design: minimizer sampling (Roberts et al. 2004),
seed-chain-extend and chaining scores as described in the minimap2 paper
(Li 2018), mate rescue and unpaired penalties as described for BWA-MEM
(Li 2013), rare-seed-first candidate selection as in SNAP (Zaharia et al.
2011) and strobealign (Sahlin 2022). All from memory; no web access was used.
