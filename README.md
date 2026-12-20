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

On a smaller 31 KB file the decoder recovered the data byte-identically at 1.61 bits per base in 3 of 3
official-simulator runs, and at 1.65 in 2 of 3.

**Limits.** These are results from ETH's simulator, not from real sequencer reads. They have not been submitted to
or verified by the challenge authors, and should not be read as an official leaderboard entry.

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
Soft-decision decoding of DNA storage reads has been published before (for example Derrick, *National Science Review*, 2024).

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
