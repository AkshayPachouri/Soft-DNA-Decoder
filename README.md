# Soft-DNA-Decoder

A decoder for DNA data storage written on error-prone, low-cost photolithographic DNA.
It groups noisy sequencing reads by strand, rebuilds each strand with a pair-HMM likelihood model,
and decodes the result with a high-rate LDPC code plus a light outer checksum layer.

## Result

Benchmark: the photolithographic-synthesis challenge of ETH Zürich's DT4DDS
(Gimpel et al., *Digital Discovery*, 2024; simulator at github.com/fml-ethz/dt4dds-challenges).
The challenge channel has about 7.5% deletions, 1.2% insertions and 2.5% substitutions per base,
80-nt strands, 200 physical copies and 50 sequencing reads per strand. The challenge asks for an
incompressible 10 MB file recovered byte-identically within one hour on consumer hardware.

**10 MiB random file (10,485,760 bytes), official simulator in `--strict` mode, three different simulator seeds:**

| Simulator seed | Result | Time from reads to file |
|---|---|---|
| 4244 | byte-identical | 39.0 min |
| 4245 | byte-identical | 37.0 min |
| 4246 | byte-identical | 39.9 min |

- Code rate: **1.55 bits per nucleotide** (1.5466; 678,009 strands of 80 nt, no constant regions).
- Hardware: a 4-core cloud machine with 15 GB RAM and no GPU (the challenge page suggests e.g. 16 cores and 32 GB).
- The best rate reported for this challenge in the challenge paper is 0.6 bits per base (DNA-RS).

**Second setting: LDPC rate 0.95 (1.60 bits per nucleotide).** Same decoder and settings, only the LDPC rate raised from 0.92
to 0.95 (`python3 encode.py input.bin designs.txt 0.95 100`, then `scripts/run_challenge.sh R1.txt designs.txt input.bin 0.95 100`):

| Simulator seed | Result | Time from reads to file | Blocks repaired by the outer layer |
|---|---|---|---|
| 6001 | byte-identical | 53.3 min | 2 |
| 6002 | byte-identical | 52.8 min | 3 |
| 6003 | byte-identical | 53.2 min | 1 |

- Code rate: **1.60 bits per nucleotide** (1.5971; 656,565 strands of 80 nt).
- This setting has less room for error than the 1.55 setting above: each run needed 1 to 3 repaired blocks, and on the same
  4-core machine it took about 53 minutes against the 1-hour limit (the machine ran slower that day; the 1.55 runs took 37-40 min).
  The rate 0.95 was picked by replaying the measured error pattern of a 1.55 run through codes of other rates: 0.96 already fails.

On a smaller 31 KB file the decoder recovered the data byte-identically at 1.61 bits per base in 3 of 3
official-simulator runs, and at 1.65 in 2 of 3.

**Limits.** These are results from ETH's simulator, not from real sequencer reads. They have not been verified by the
challenge authors, and should not be read as an official leaderboard entry.

## Second benchmark: DNA decay

ETH's second challenge simulates DNA stored for about five half-lives: few strands survive intact, and the decoder must rebuild
each strand from broken fragments (about 0.5% substitutions, 2.3% breakage per base, 10 physical copies, 30x sequencing).

**10 MiB random file (10,485,760 bytes), official simulator, `decay --strict`, three simulator seeds:**

| Simulator seed | Result | Time from reads to file |
|---|---|---|
| 4245 | byte-identical | 101 s |
| 4246 | byte-identical | 116 s |
| 4247 | byte-identical | 97 s |

- Code rate: **1.57 bits per nucleotide** (1.5661; 357,097 strands of 150 nt, no constant regions), on the same 4-core machine.
- The best rate reported for this challenge in the challenge paper is 1.1 bits per base (DBGPS).
- The base-confidence table was fitted on a run with seed 4244, which is why that seed is not in the table.
- The margin is thin: in every run the outer CRC + XOR layer had to repair 2 or 3 LDPC blocks that settled on a wrong codeword.
  Two such blocks in one group of 100 would make the file fail.

Method (`decay/`): each 150-nt strand is 66 nt payload, an 18-nt index (20-bit strand number + 16-bit CRC) and 66 nt payload.
The decoder cuts the adapter and the C/T tail from each read, counts 23-mers, starts each strand at the 23-mer that begins with a
valid index, walks the k-mer graph both ways taking the best-supported next base, turns the read counts into calibrated bit
confidences, and decodes with LDPC rate 0.90 plus the same outer layer.

```
make
cd decay/py && python3 codec_decay.py input.bin ../../designs.txt 0.90 100 && cd ../..
# simulate with the official ETH binary: dt4dds-challenges decay designs.txt R1.txt R2.txt --strict -f txt
scripts/run_decay.sh R1.txt designs.txt input.bin
```

These are simulator results; they have not been checked by the challenge authors.

## Real reads: Microsoft clustered nanopore dataset

This tests one part of the decoder on real sequencer data: rebuilding each strand from its noisy reads. It does not test
decoding a whole file. Data: Microsoft's Clustered Nanopore Reads dataset (Srinivasavaradhan et al., ISIT 2021,
github.com/microsoft/clustered-nanopore-reads-dataset): 10,000 random strands of 110 nt, read on an Oxford Nanopore MinION,
269,709 reads already grouped by strand. A strand counts only if the rebuilt sequence matches the reference exactly.

| Setting | Strands scored | Rebuilt exactly |
|---|---|---|
| First try, no tuning | all 10,000 | 94.77% |
| Tuned on strands 1 to 2,500 only | strands 2,501 to 10,000 | 94.96% |
| Same tuned settings | all 10,000 | 95.10% |
| Improved rebuilder (see below), tuned on strands 1 to 2,500 only | strands 2,501 to 10,000 | **96.24%** (7,218 of 7,500) |
| Same improved settings | all 10,000 | **96.50%** (9,650) |

All 10,000 strands take about 4 minutes on 4 cores. The best published figure we found for this dataset is 94.77% (BBS,
as quoted in its 2025 bioRxiv preprint, which also lists DNA-GAN at 91.73% and DNAformer at 85.42%). We did not check that
those papers scored the same set of strands, so this result is roughly level with the best published one, not a clear win.
The improved rebuilder searches more candidate edits when fixing the strand length, uses more reads while polishing, and
lets the deletion rate depend on the length of the letter run (on these reads a base inside a run of 5 or more is dropped about
6 times as often as a lone base). The held-out strands 2,501 to 10,000 were scored once, after the settings were frozen. 16 strands
have no reads at all, so 99.84% is the most any method can reach without guessing. Most remaining misses are one wrong base inside
a run of the same letter, where only a few reads support either answer. The improved run takes about 13 minutes for all 10,000
strands on 4 cores.

```
make
git clone https://github.com/microsoft/clustered-nanopore-reads-dataset microsoft/clustered-nanopore-reads-dataset
cd microsoft && python3 run_cnr.py            # all 10,000 strands
SUB=2500:10000 python3 run_cnr.py             # test strands only
```

## Method

1. **Read handling:** cut the Illumina adapter from R1, shuffle, greedy 15-mer clustering on half of the reads,
   vote-based drafts, deduplicate drafts that share 15-mers, assign every read to a draft (at least 4 shared 15-mers),
   and a second clustering round for reads left over.
2. **Strand reconstruction:** for each cluster (up to 12 reads): vote draft, likelihood polishing under a pair-HMM
   with truncated ends, forced to the 80-nt design length, then a fixed-length polish in which every single edit is
   scored exactly from per-read forward/backward matrices (`src/splice.c`) and paired shift moves are tried for the
   indels that come close. Forward/backward then gives per-base likelihoods.
3. **Error correction:** each strand carries a 10-nt index and a 2-nt check. Payload bits from all strands are
   interleaved into IRA (staircase) LDPC codewords (n = 32768, rate 0.92, sum-product decoding). An outer layer adds a
   CRC32 to every block and one XOR parity block per 100 blocks, which catches and repairs a block that converges to
   a wrong codeword.

Per-base confidence is passed to the LDPC decoder as bit likelihoods. At this read depth hard decisions also decode
small files; the gains come mainly from accurate strand reconstruction, careful clustering and a high-rate code.
Soft-decision decoding of DNA storage reads has been published before (for example Derrick, Ding et al., *National Science Review*, 2023).

## Usage

Requirements: gcc with OpenMP, Python 3 with numpy.

```
make
# encode: file -> designs.txt (one 80-nt strand per line)
cd py && python3 encode.py input.bin ../designs.txt 0.92 100 && cd ..
# simulate with the official ETH binary (not included here), then decode and time:
scripts/run_challenge.sh R1.txt designs.txt input.bin 0.92 100
```

`designs.txt` is used by the decoder only to know how many strands exist; `input.bin` only for the final comparison.

## Licence

MIT, see LICENSE. The ETH simulator is not part of this repository; it is GPLv3 and available from its authors.
