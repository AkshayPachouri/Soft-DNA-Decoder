# Soft-DNA-Decoder

A decoder for DNA data storage written on error-prone, low-cost photolithographic DNA.
It groups noisy sequencing reads by strand, rebuilds each strand with a pair-HMM
likelihood model, and decodes the result with a high-rate LDPC code.

## What it has measured so far

Benchmark: the photolithographic-synthesis challenge of ETH Zürich's DT4DDS
(Gimpel et al., *Digital Discovery*, 2024; simulator at github.com/fml-ethz/dt4dds-challenges).
The challenge channel has about 7.5% deletions, 1.2% insertions and 2.5% substitutions per base,
80-nt strands, 200 physical copies and 50 sequencing reads per strand.

| File | Code rate | Runs on the official simulator | Result |
|---|---|---|---|
| 31 KB random file | 1.61 bits per base | 3 | byte-identical in 3 of 3 |
| 31 KB random file | 1.65 bits per base | 3 | byte-identical in 2 of 3 |

The best rate reported for this challenge in the challenge paper is 0.6 bits per base (DNA-RS).

**Not yet done.** The challenge itself asks for a 10 MB file recovered byte-identically within
one hour on consumer hardware. That full run has not been completed yet, so the numbers above are
not a challenge entry and are not a record. All reads are simulated; nothing here has been tested
on real sequencer reads.

## Notes on the method

- Strand reconstruction: vote-based draft, then likelihood polishing of single and paired edits
  (scored exactly from per-read forward/backward matrices), forced to the design length.
- Error correction: IRA (staircase) LDPC, n = 32768, rate 0.95, sum-product decoding, interleaved
  across strands. Each 80-nt strand carries a 10-nt index and a 2-nt check.
- Per-base confidence is passed to the LDPC decoder as bit likelihoods. At this read depth
  (50 reads per strand) hard decisions also decode; the gain comes mainly from accurate strand
  reconstruction plus a high-rate code. Soft-decision decoding of DNA storage reads has been
  published before (for example Derrick, *National Science Review*, 2024).

## Code

Source code will be added to this repository.

## Licence

MIT, see LICENSE.
