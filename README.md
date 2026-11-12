# Ferrite

Ferrite maps paired short reads through minimizer clustering and candidate alignment, and single-end long reads through anchor chaining and approximate CIGAR construction.

| Fact | Value |
| --- | --- |
| Category | readmapping |
| Built by | Claude Opus 5 (high) |
| Source | C++, Python; 1815 lines of code |

Rank 8 of 21 in the readmapping Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 84.6 | 83.5 |
| Quality | 96.8 | 97.0 |
| Speed | 36.6 | 30.0 |

## How it works

![Ferrite, readmapping, 13 stages: Index reference minimizers; Estimate insert sizes; Collect read seed hits; Rescue repetitive seeds; Group hits by diagonal; Score ungapped; Chain anchors; Align with affine gaps; Reseed weak mates; Rescue mate placements; Choose mate placements; Build CIGAR from anchors; Assign MAPQ and emit SAM](docs/flow.svg)

*Figure 1. How Ferrite works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

It reads a FASTA reference and manifest-listed FASTQ files, using a Python helper for gzip decompression.
The C++ implementation stores reference bases as byte codes and packed two-bit words, and builds a canonical minimizer index with positions and strand bits.
Short-read queries prioritize rare seeds within a hit budget and cluster hits by strand and diagonal.
Candidates undergo packed mismatch counting, with banded affine-gap alignment when needed; weak results trigger denser k-mer queries.
Pair selection combines alignment scores, a pairing bonus and an estimated insert-length penalty, with window searches for mate rescue.
Long reads use bounded dynamic programming within up to ten diagonal groups.
Their CIGARs encode anchor blocks, intervening displacements and extrapolated ends without base-level alignment.
SAM output contains score-based MAPQ, sets template length to zero and omits sequence and quality.

## Design compared with established tools

![Ferrite ranks 8 of 21 in readmapping (Combined 84.6, SOTA baseline 83.5). It uses 16 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. Ferrite beside the established readmapping tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Ferrite. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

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
(cd readmapping-ferrite/tool && bash build.sh)
```

Run the tool with four arguments: the reference, the manifest, the output file and the number of threads.
The tool builds its index during the run.

```bash
bash readmapping-ferrite/tool/run.sh ref.fa manifest.tsv out.sam 8
```

`out.sam` holds the alignments as SAM text; the tool may leave out the header lines.
To make a sorted and indexed BAM file with samtools (`-T ref.fa` supplies the contig names when the SAM file has no header):

```bash
samtools view -b -T ref.fa out.sam | samtools sort -o out.bam -
samtools index out.bam
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `1a4ab57b957bc6979ce7ed79abc7738c86fa4dfa69ede72b3d96534f447ba15a`.
Catalog key: `readmapping/agent/claude-opus-5`.


## License

See [LICENSE](LICENSE).
