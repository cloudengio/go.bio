# Regression test data

These fixtures are copied, unmodified, from the test suites of the tools
that the regression tests compare against. Each directory carries the
license of the project it came from.

| Directory | Source | Commit | License |
|---|---|---|---|
| `seqkit/` | [shenwei356/seqkit](https://github.com/shenwei356/seqkit) `tests/` | `cf670d5ce14dddfaebd88d322512c9924c951e7b` | MIT |
| `minimap2/` | [lh3/minimap2](https://github.com/lh3/minimap2) `test/` | `9bbf994c25831ff695311eef91ea9c4f73dff214` | MIT |

What each fixture exercises:

- `seqkit/contigs.fa`: nine poly-A contigs of lengths 2–10, used by seqkit to
  test N50 and L50.
- `seqkit/hairpin.fa.gz`: miRBase hairpins, 28,645 RNA records with `U`,
  `N` and a few other IUPAC codes.
- `seqkit/SIRV_150601a.fasta`: seven spike-in transcript genomes (223 kb).
- `seqkit/viruses.fasta`, `seqkit/hsa.fa`, `seqkit/mouse-p53-cds.fna`,
  `seqkit/Lactococcus-lactis-phage-BK5-T-ORF25.fasta`: small DNA/RNA records
  with descriptions.
- `seqkit/titin.fas`: a single 18 kb protein.
- `seqkit/empty_id_and_seq.fa`: records with empty IDs and sequences, which
  seqkit accepts and cloudeng.io/bio deliberately rejects.
- `minimap2/MT-human.fa`, `minimap2/MT-orang.fa`: human and orangutan
  mitochondrial genomes, aligned by minimap2's own tests.
- `minimap2/t-inv.fa`, `minimap2/q-inv.fa`: a target and reads containing
  inversions, which minimap2 reports with `tp:A:I` records.

The larger data sets (genomes for ANI, simulated reads for PAF, assemblies
with soft-masking and N runs, and k-mer test sequences) are generated
deterministically by the tests rather than stored here.
