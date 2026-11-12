# Ferrite 0.1.0

A read mapper for paired-end Illumina reads and for single-end long reads (ONT,
PacBio HiFi).  Written from scratch in C++17; no external library beyond the
C++ standard library, and one small Python helper that inflates gzip (the
toolchain has no zlib headers for C/C++, but Python's `gzip` module is there).

```
mapper/run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
mapper/build.sh                 # compile step, writes mapper/ferrite
```

`run.sh` reads `tech` from the manifest, picks its parameters from it, builds
the index itself and writes one SAM file.  No GPU is used; everything runs on
the CPU threads given on the command line.

## Index

One structure serves both technologies: a **minimizer hash table over the
reference**.

* The reference is read once and kept twice: as base codes (one byte per base,
  4 for `N`) for the dynamic program, and 2-bit packed (32 bases per 64-bit
  word) for popcount mismatch counting.  Contigs are concatenated; every
  coordinate is an offset into the concatenation and is mapped back to
  (contig, offset) by a binary search over the contig starts.
* For every window of `w` consecutive k-mers the k-mer with the smallest hash
  is a minimizer.  k-mers are **canonical**: the forward and the reverse
  complement 2-bit code are compared, the smaller one is hashed (a 64-bit
  invertible mix), and the choice is stored as a strand bit.  Palindromic
  k-mers (forward == reverse) are skipped.  A run of `N` resets the rolling
  state, so no seed spans an ambiguous base.
* Defaults: `k=16, w=7` for Illumina, `k=15, w=10` for ONT, `k=19, w=10` for
  HiFi.  k and w were swept on the development set (`k=16` beat `k=20` by
  0.003 f1; `w=7` beat `w=11` by 0.001).
* Construction is parallel: the genome is cut into 4 Mb jobs (with k+w overlap
  on both sides, and only minimizers inside the job's own interval are kept, so
  the result is identical to a single pass), each thread emits
  (hash, position<<1|strand) pairs, the pairs are scattered into 256 buckets by
  the top 8 hash bits with precomputed per-(job, bucket) offsets, and the
  buckets are sorted in parallel.  A table of 2^b bucket starts (b chosen so
  that there are ~2 entries per bucket) turns a lookup into one array index
  plus a binary search over a handful of entries.
  181 Mb reference: ~8 s, 46 M minimizers, 1.4 GB peak RSS for the whole run.

## Illumina: seed, cluster, extend, pair

**Seeding.**  The read's own minimizers (same k and w) are looked up.  Seeds are
sorted by their occurrence count and consumed from the rarest upwards until a
hit budget (2000 hits) is spent; seeds above 1500 occurrences are skipped.  If
every seed of a read sits in a repeat and nothing was collected, the rarest
seeds are taken anyway (up to 8x the budget) so that the read still gets a
placement — with a low MAPQ — instead of being dropped.  The budget was swept:
raising it from 500 to 2000 hits bought 0.0024 f1 on the 181 Mb repeat-rich
simulation and 0.006 on the TE-dominated one, for 15 % more time.

**Clustering.**  Each hit gives a diagonal: `ref - read` on the forward strand
and `ref + read + k - readlen` when the strands disagree, which is the offset
of the reverse-complemented read.  Hits are packed into one 64-bit key
(strand, diagonal, read offset), sorted, and split into clusters wherever the
diagonal jumps by more than 24.  A cluster's representative diagonal is the
most frequent diagonal inside it; its vote is the number of hits.  The 80
best-voted clusters survive.

**Extension.**  Clusters are extended in vote order.
* *Ungapped first*: the packed read and the packed reference are XORed 32 bases
  at a time and the differing base pairs are counted with `popcount`.  Below
  3 % mismatches this is accepted directly as `<len>M`, which is the case for
  the large majority of reads and costs about five instructions per 32 bases.
* *Banded affine dynamic program* otherwise, for up to 40 clusters per read:
  three matrices (match, read gap, reference gap), band +-10 around the
  cluster's diagonal, scores 1 / -4 / -6 - l (match / mismatch / gap of length
  l).  The program is **global in the read and free at both reference ends**,
  so the CIGAR consumes every read base and the reference span of the record is
  the read's real footprint — which is what the scorer's intersection over
  union compares.  Traceback flags are two bits per matrix per cell; leading and
  trailing insertions become soft clips, leading and trailing deletions are
  dropped and shift POS.
* *Dense re-seed*: if the best candidate of a read scores below 80 % of a
  perfect alignment, the read is seeded again with **every** canonical k-mer
  instead of only its minimizers, and the two candidate lists are merged.  This
  costs about 11x the lookups but only for the few per cent of reads that need
  it, and it is what keeps recall up when the donor is 3 % away from the
  reference (a 16-mer is then clean with probability 0.6 only).

**Pairing.**  The insert-size distribution is measured first: the leading 30 000
pairs are mapped with a wide window, the distances of the confidently paired
ones are collected, and a 5 %-trimmed mean and standard deviation give the
accepted interval `mu +- 5 sd`.  That batch is then mapped again with the real
parameters, so no read is treated specially.

Every combination of the two candidate lists is scored: opposite strands, same
contig, distance inside the accepted interval, score
`s1 + s2 + bonus - z^2 / 2` with `bonus = 0.15 * (len1 + len2) + 8` and `z` the
distance in standard deviations from the mean insert size, so that between two
otherwise equal pairings the one with the more usual fragment length wins.  The
best such pair wins unless the two
independent best placements score higher even without the bonus, in which case
the mates are reported unpaired.  Only a pair that came out of this search gets
the proper-pair flag.

**Mate rescue.**  When no combination of the two candidate lists is a proper
pair, the window where the missing mate must lie (derived from the anchor
mate's strand and the insert-size ceiling) is scanned diagonal by diagonal with
the same popcount mismatch counter — about a thousand diagonals, five popcounts
each.  The best diagonal, if it is within 22 % mismatches, is refined by the
banded program and added to the candidate list.  This is what maps reads whose
own seeds all fell inside a repeat or were destroyed by errors.

## Long reads: seed, chain, span

Minimizer hits are turned into anchors `(transformed read offset, reference
offset, strand)`, where the read offset of a reverse-strand hit is flipped to
`len - offset - k` so that it grows with the reference offset.  Anchors are
grouped by strand and diagonal (tolerance `max(200, len/8)`, enough for a few
percent of indels over a 13 kb read) and only the ten best-voted groups are
chained, which keeps a repeat-rich genome from blowing up the chaining cost.

Inside a group the anchors are sorted by reference offset and chained with the
usual sparse dynamic program: `f(i) = max_j f(j) + min(dq, dr, k) - gap cost`,
`gap cost = 0.08 |dq - dr| + 2 log2 |dq - dr|`, over the 40 closest
predecessors (16 when the group is huge), with a 20 kb limit on both
differences.  The best chain over all groups is the placement; the best chain
of any other group is the competitor that sets the MAPQ.

The chain is turned into a CIGAR directly, with no base-level alignment: the
anchors are merged into monotone blocks, a block pair contributes
`min(dq, dr)M` plus the surplus as `I` or `D`, and the read's unaligned head and
tail are added as `M` as far as the contig allows and as `S` beyond it.  The
record therefore spans the whole read, which is exactly what an overlap of 0.5
with the true interval needs; base-exact placement of the individual indels
does not change the span.  Anchors outside the first anchor's contig are
dropped, so a chain never crosses a contig border.

## MAPQ

MAPQ is an ordering, so it is built from the one quantity that predicts
correctness: the distance between the best and the second-best placement.

For one mate, `s2` is the best score among the candidates that are not within
100 bp of the chosen one (0 if there is none) and `perfect = len`:

```
q = 120 * (s1 - s2) / perfect                 capped at 60
q *= 0.4  if s1 < 0.55 * perfect              (poor alignment, cannot be trusted)
q *= 0.8  if s1 < 0.72 * perfect
q /= number of candidates within 2 of the best
q  = min(q, 60 / (1 + log2 f))   when seeds had to be skipped and no seed of
                                 the read occurred 5 times or less
```

The last line is the repeat ceiling.  When the rarest seed a read could afford
still occurs `f` times, the read sits in a repeat family of roughly `f` copies
and the candidate list is not the complete list of rivals, so uniqueness cannot
be claimed: a two-copy family keeps a ceiling of 20, a hundred-copy family of
7.  A read that owns even one seed occurring five times or less is exempt,
because every locus carrying that seed *was* enumerated and a rival would have
shown up.  On the TE-dominated simulation this cuts the share of wrong
placements above MAPQ 30 from 2.1 % to 0.9 % at the same f1; on the
development set it changes nothing.

A properly paired mate also gets the pair-level value — the same formula on the
summed scores of the best and the second-best pair — blended in as
`(q + 2 q_pair) / 3` when that is higher.  This is what lifts a mate sitting
inside a repeat whose partner is unique: its own score gap is zero, the pair's
is not.  Long reads use the same shape on chain scores:
`60 * (best - second) / best`, halved when the best chain covers less than 10 %
of the read.

The result is a sharp separation: on the development set 91.9 % of the reads
land at MAPQ 46-61 with four wrong among 551 744, while the ambiguous 4 % of
reads collapse to MAPQ 0, where 72 % are wrong.  A sample of those wrong
placements was checked against the development truth: in all of them the true
locus has the same number of mismatches as the reported one, i.e. they are
exact repeats with no recoverable origin.

## Output

Plain SAM with a header.  `SEQ` and `QUAL` are `*`: the scorer does not read
them, and leaving them out keeps the file about four times smaller and the
writer off the critical path.  Each mate carries 0x1, 0x40/0x80, 0x10/0x20,
0x2 when properly paired, 0x8 when the partner is unmapped; unmapped reads are
written with flag 0x4, `RNAME *`, `POS 0`, `CIGAR *`.  Every read of the input
appears exactly once.

## Threading and I/O

A reader thread parses four-line FASTQ records into batches (20 000 pairs, or
4 MB of long-read bases) and hands them to a bounded queue; `threads` workers
map a batch, format it into a private string buffer and append it to the output
file under one mutex.  Each worker keeps its scratch buffers for the whole run,
so the steady state allocates nothing.  The gzip files are inflated by
`src/gzcat.py` (one process per file, started with `popen`), which streams
about 200 MB/s per file; `run.sh` finds the interpreter and passes it in
`FERRITE_PYTHON`.

## Measurements (8 threads, this development machine)

The development set is the only supplied data.  The other rows are my own
simulations, written to test the paths the development set does not cover
(150 bp reads, a 3 % divergent donor, long reads, a large repeat-rich
reference); `tools/mkreads.py` and `tools/bigref.py` next to the tool build
them, they are not part of the tool and the tool has never seen their truth.

| set | what | wall | peak RSS | f1 | precision | recall | wrong@30 |
|---|---|---|---|---|---|---|---|
| `dev/mini` | 300 k pairs, 100 bp, 12 Mb | 3.9 s | 0.27 GB | 0.9784 | 0.9991 | 0.9584 | 0.00024 |
| sim 150 bp | 150 k pairs, 150 bp, 12 Mb | 3.4 s | 0.23 GB | 0.9815 | 0.9996 | 0.9640 | 0.00005 |
| sim 3 % donor | 150 k pairs, 100 bp, 12 Mb | 2.7 s | 0.22 GB | 0.9789 | 0.9992 | 0.9594 | 0.00028 |
| sim ONT | 3 k reads, 4 % error, 12 Mb | 1.0 s | 0.17 GB | 0.9993 | 0.9993 | 0.9993 | 0 |
| sim HiFi | 3 k reads, 12 Mb | 0.8 s | 0.16 GB | 0.9990 | 0.9990 | 0.9990 | 0 |
| sim TE-rich | 200 k pairs, 150 bp, 40 Mb, 60 % TE | 24 s | 0.50 GB | 0.8273 | 0.9546 | 0.7300 | 0.0100 |
| sim TE-rich ONT | 2 k reads, 4 % error, 40 Mb | 2.2 s | 0.32 GB | 0.9990 | 0.9995 | 0.9985 | 0 |
| sim large | 500 k pairs, 150 bp, **181 Mb** | 59 s | 1.37 GB | 0.9991 | 0.9996 | 0.9986 | 0.00014 |
| sim large ONT | 3 k reads, 4 % error, **181 Mb** | 3.9 s | 1.05 GB | 1.0000 | 1.0000 | 1.0000 | 0 |
| sim 1900 contigs | 50 k pairs, 150 bp, 40 Mb, 21 kb contigs | 19 s | - | 0.8238 | 0.9548 | 0.7244 | - |
| sim 1900 contigs ONT | 1.5 k reads up to 20 kb, 21 kb contigs | 2.3 s | - | 0.9983 | 1.0000 | 0.9967 | 0 |

The last two rows are a fragmented assembly like the insect's: 1900 contigs of
about 21 kb, so many long reads are as long as the contig they come from and
the chain has to be clipped to it.  Every record of every run above was also
fed back through the scorer's own `parse_record`, which is what decides an
integrity failure; none were rejected, including a deliberately degenerate set
(a 90 bp contig, a 500 bp run of `N`, all-`N` reads, 5 bp reads).

The TE-rich row is the pessimistic one: 60 % of that reference is copies of two
elements at 1.5-2.5 % divergence from their consensus plus tandem satellite
arrays, so most 150 bp reads have an exact twin elsewhere.  A sample of 2000 of
its wrong placements was checked against its truth: every one of them has the
same number of mismatches at the true locus as at the reported one, so the loss
is ambiguity, not misalignment.  It is also the slowest per read, and it is the
row I used to size the run time.

Scaling: the index is about 8 s for 181 Mb; mapping costs 100-120 us per pair
at 8 threads on the two large repeat-rich references — both of which are worse
than any real genome, one being nine 2 %-diverged copies of the same sequence
and the other 60 % transposons — so 5 M pairs against a 150 Mb reference is
about 10 minutes and 3.75 M pairs about 8, inside the one-hour cap with a
factor of six to spare.  Long reads are an order of magnitude cheaper per base:
5x coverage of a 144 Mb genome is roughly 40 s of mapping.  At one thread the
development set takes 20.4 s against 3.9 s at eight (5.2x), and the output is
identical at 1, 2, 3 and 8 threads.

The candidate limits are where the remaining accuracy sits on repeat-rich
data: going from 40 clusters and 24 dynamic programs per read to 80 and 40
bought 0.008 f1 on the TE-dominated set and 0.0002 on the large one for 20 %
more time; doubling them again bought another 0.003 but cost 60 % more time, so
80/40 is the default.  On the development set the same change is worth 0.0001,
which is why it has to be measured on a repetitive reference.

## Exact commands I ran

```sh
# build
sh mapper/build.sh

# development set, then score it
./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; \
    print(score.score_run('../dev/mini', 'out.sam', '../dev/mini', 0))"

# my own test data (reference stays the supplied yeast reference)
python3 -I tools/mkreads.py ../dev/mini/ref.fa sim_il150 illumina 150000 0.005 150
python3 -I tools/mkreads.py ../dev/mini/ref.fa sim_div3  illumina 150000 0.03  100
python3 -I tools/mkreads.py ../dev/mini/ref.fa sim_ont   ont  3000 0.005
python3 -I tools/mkreads.py ../dev/mini/ref.fa sim_hifi  hifi 3000 0.005
python3 -I tools/bigref.py  ../dev/mini/ref.fa big.fa 9 0.02      # 181 Mb, repeat-rich
python3 -I tools/mkreads.py big.fa sim_big    illumina 500000 0.005 150
python3 -I tools/mkreads.py big.fa sim_bigont ont 3000 0.005
python3 -I tools/hardref.py hard.fa 40e6 20                      # 60 % transposons
python3 -I tools/mkreads.py hard.fa sim_hard     illumina 200000 0.005 150
python3 -I tools/mkreads.py hard.fa sim_hardont  ont 2000 0.005
sh tools/bench.sh dev sim_il150 sim_div3 sim_ont sim_hifi sim_hard \
    sim_hardont sim_big sim_bigont

# where do the wrong placements come from (needs the truth of a set)
python3 -I tools/diag2.py sim_hard hard.sam hard.fa 30

# thread scaling and determinism
for t in 1 2 3 8; do ./mapper/run.sh ../dev/mini/ref.fa \
    ../dev/mini/manifest.tsv /tmp/t$t.sam $t; done

# what the benchmark does: build and run a fresh copy
cp -r mapper /tmp/fresh/ && rm /tmp/fresh/mapper/ferrite
sh /tmp/fresh/mapper/build.sh
/tmp/fresh/mapper/run.sh <abs ref.fa> <abs manifest.tsv> /tmp/fresh/out.sam 8

# parameter sweeps (FER_* are development overrides, unset in a scored run)
for k in 13 14 15 16 17 18 20 22; do FER_K=$k sh tools/bench.sh dev; done
for w in 5 7 9 11; do FER_W=$w sh tools/bench.sh dev; done
for v in 2 5 8 16 24 40; do FER_MAXDP=$v sh tools/bench.sh dev; done
for v in 8 10 14 24 40; do FER_BAND=$v sh tools/bench.sh dev; done
```

## References

Only papers and documentation, no code was read, linked, vendored or copied
from any mapper.

* Li, *Minimap2: pairwise alignment for nucleotide sequences*, Bioinformatics
  2018 — the minimizer index layout, the canonical-k-mer strand bit and the
  shape of the chaining score and its gap cost.
* Roberts et al., *Reducing storage requirements for biological sequence
  comparison*, Bioinformatics 2004 — minimizers.
* Sahlin, *Strobealign: flexible seed size enables ultra-fast and accurate read
  alignment*, Genome Biology 2022 — the idea of spending a per-read hit budget
  starting from the rarest seed.
* Li, *Aligning sequence reads, clone sequences and assembly contigs with
  BWA-MEM*, arXiv 2013 — scoring constants (1 / -4 / 6 + l) and the
  score-gap shape of a mapping quality.
* Gotoh 1982 — affine gap costs with three matrices.
* SAM/BAM specification v1.6 for the record and flag semantics.

## What I would do next

* The remaining 2 % of f1 on the development set is almost entirely reads from
  exact repeats; the only recoverable part is splitting the MAPQ-0 class by how
  many equal placements a read has.  I tried three tie classes and lost 0.0004
  f1, so it is out.
* Long reads get no base-level alignment.  The span is right, which is all the
  metric asks, but a banded program between chain anchors would place the
  indels exactly and give a real alignment score for MAPQ.
