# Tamarin

Tamarin is a CPU read mapper. It refines short-read seed matches with local alignment and places long reads by chaining seed matches.

| Fact | Value |
| --- | --- |
| Category | readmapping |
| Built by | Claude Fable 5.2 (xhigh) |
| Source | C++; 2387 lines of code |

Rank 1 of 21 in the readmapping Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 92.2 | 83.5 |
| Quality | 97.6 | 97.0 |
| Speed | 72.2 | 30.0 |

## How it works

![Tamarin, readmapping, 12 stages: Sketch reference minimizers; Index seed positions; Estimate fragment lengths; Collect read seed hits; Cluster short-read hits; Refine short-read alignments; Score mate placements; Rescue weak mates; Set short-read MAPQ; Chain long-read anchors; Retry weak chains; Project chains and set MAPQ](docs/flow.svg)

*Figure 1. How Tamarin works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

Tamarin builds a minimizer index from the supplied reference on every run.
It selects short sequence seeds from sliding windows, stores their reference positions and strands, and searches the same seeds in reads.
Default seed lengths and window widths differ for Illumina, Oxford Nanopore and HiFi reads.
The benchmark times the run.sh call, including reference loading and index construction.
For short reads, it starts with less repetitive seeds and groups their matches by strand and approximate alignment diagonal.
It gives priority to candidates with a compatible mate.
Packed-base comparisons provide an initial ungapped score, with mismatch costs based on read quality.
This packed representation treats ambiguous bases as A.
Candidates with clipped ends that could improve the best score can receive a single-indel refinement or banded local alignment with affine gap costs.
Candidate and refinement budgets limit the search.
The final CIGAR extends a local alignment to the read ends with M operations; only reference-contig boundaries cause soft clipping.
For paired reads, Tamarin estimates the insert-size distribution from confident pairs in the first batch, with a fixed fallback when too few pairs qualify.
It scores pair orientation and distance, and can rescue a weak mate by searching nearby reference 11-mers.
Mapping quality falls as competing candidates score closer to the best one.
For unpaired placements, each mate has caps for repetitive or truncated searches and low alignment scores.
For a selected pair, both mates must trigger the corresponding condition before those caps apply.
These values are heuristic confidence scores.
For long reads, Tamarin chains minimizer matches with bounded searches over earlier anchors.
Missing or weak first-pass chains trigger a second pass that admits more repetitive seeds and searches farther back.
It builds the CIGAR from read and reference distances between selected chain anchors, with read ends written as M operations.
It does not perform base-level long-read alignment.
If the reference and read spans between the outer anchors differ by more than 20 bases and more than 10% of that read span, it places the read as an ungapped block on the median anchor diagonal and caps mapping quality at 3.
The benchmark measures placement by contig, strand and interval overlap; that score does not validate the inferred indel positions.
The mapper reads the first manifest data row and writes primary records in unsorted SAM, with * in the sequence and quality fields.
Paired reads are matched by input order.
It silently drops incomplete trailing FASTQ records and unmatched mate tails.
It also ignores decompressor exit status and final output-write errors.
These are source-level limits.
A full check of the seven evaluated outputs found that every supplied read had exactly one primary record, with no unknown names, SAM-format errors or placements outside the reference contigs.

## Design compared with established tools

![Tamarin ranks 1 of 21 in readmapping (Combined 92.2, SOTA baseline 83.5). It uses 16 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. Tamarin beside the established readmapping tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Tamarin. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for readmapping.

### Run it on your own data

You need a reference genome as a FASTA file and the reads of one sample as FASTQ files: paired Illumina reads, or single-end Oxford Nanopore or PacBio HiFi reads.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `ref.fa` | The reference as FASTA text, not compressed, with all bases in upper case. Each header line holds only the contig name. |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates, with the pairs in the same order in both; for `ont` or `hifi` one file. |

The benchmark references held 4.6 to 152 Mb, the Illumina reads were pairs of 100 or 150 bases, and the long reads were 0.5 to 95 kb long.
Its FASTQ files had four lines for each read and were compressed with gzip.
The first command of the example writes your reference `genome.fa` in upper case and without header descriptions.
The second command makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`.

```bash
awk '/^>/ { print $1; next } { print toupper($0) }' genome.fa > ref.fa
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd readmapping-tamarin/tool && bash build.sh)
```

Run the tool with four arguments: the reference, the manifest, the output file and the number of threads.
The tool builds its index during the run.

```bash
bash readmapping-tamarin/tool/run.sh ref.fa manifest.tsv out.sam 8
```

`out.sam` holds the alignments as SAM text; the tool may leave out the header lines.
To make a sorted and indexed BAM file with samtools (`-T ref.fa` supplies the contig names when the SAM file has no header):

```bash
samtools view -b -T ref.fa out.sam | samtools sort -o out.bam -
samtools index out.bam
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `67bbb6e3ab7f9cd0b91b21bd890f0ac5b06889d798689b98570faf086130b2d8`.
Catalog key: `readmapping/agent/claude-fable-5-2/67bbb6e3ab7f9cd0b91b21bd890f0ac5b06889d798689b98570faf086130b2d8`.

Code overlap with established packages: 0.4%.


## License

See [LICENSE](LICENSE).
