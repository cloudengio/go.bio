# Package [cloudeng.io/bio](https://pkg.go.dev/cloudeng.io/bio?tab=doc)

```go
import cloudeng.io/bio
```

Package bio provides libraries and command-line tools for parsing, indexing,
filtering, and summarizing bioinformatics file formats.

Format libraries live under formats/:
  - formats/fasta and formats/fasta/index: FASTA streaming parser,
    statistics, boolean filtering, and binary FM/k-mer/ID indexes (.fidx).
  - formats/paf and formats/paf/ani: PAF alignment parser, statistics,
    boolean filtering, and pairwise ANI computation (paf2ani / MUMmer
    delta-filter).
  - formats/delta and formats/delta/multiset: MUMmer .delta parser, writer,
    PAF converter, boolean filtering, statistics, pairwise ANI computation,
    and parallel multiset-hash comparison/digests.
  - formats/ani: parser, normalizer, filter, and statistics for ANI tables
    (fastANI, skani, BLAST, MUMmer, Mash, sourmash, paf ani TSV).
  - formats/compare: sharded comparison for large ANI tables and raw
    alignment streams (PAF and MUMmer .delta).
  - formats/graphml and formats/graphml/index: streaming GraphML parser,
    XML writer, boolean filtering, aggregate topology/cluster statistics,
    binary indexes (.gidx), and FASTA index cross-referencing.

Command-line tools live under cmd/:
  - cmd/fasta: fasta list, filter, stats, index, lookup, operands
  - cmd/paf: paf filter, ani, compare, stats, operands
  - cmd/delta: delta filter, topaf, ani, compare, multiset {digest,
    compare}, stats, operands
  - cmd/ani: ani filter, compare, stats, operands
  - cmd/dedup: dedup prep-inputs, mobmess expand, mobmess lookup
  - cmd/graphml: graphml index, filter, stats, clusters, members, items,
    neighbors, operands




# CLI Cookbook

All commands live under `cmd/` and share consistent conventions:

- **Input**: pass `[file]` (plain or `.gz`, auto-detected by magic bytes) or omit / pass `-` for stdin.
- **Output**: `--output=<path>` writes atomically via a temporary file and refuses to overwrite the input file; omit `--output` for stdout.
- **Boolean filters**: `<cmd> filter` and most `<cmd> stats` accept `--expr='<boolean expression>'`. Run `<cmd> operands` to list every supported operand and operator for that format.
- **Formats**: `stats` and query subcommands support `--format=text`, `--format=json`, and (where tabular rows apply) `--format=tsv`.

## Running or Installing the Tools

Run directly from the repository root:

```sh
go run ./cmd/fasta --help
go run ./cmd/paf --help
go run ./cmd/delta --help
go run ./cmd/ani --help
go run ./cmd/dedup --help
go run ./cmd/graphml --help
```

Or build binaries into your `$GOBIN` / `PATH`:

```sh
go install ./cmd/fasta ./cmd/paf ./cmd/delta ./cmd/ani ./cmd/dedup ./cmd/graphml
```

The examples below use `fasta`, `paf`, `delta`, `ani`, `dedup`, and `graphml` (replace with `go run ./cmd/<tool>` if running without installing).

---

## `fasta` — Sequences, Indexing, and Lookup

### Build a FASTA Index (`.fidx`)

Choose the mode matching your workload:

```sh
# Fastest & smallest: sequence IDs, descriptions, and lengths only.
# Ideal for graphml --fasta-index and id-in / qname-in / member-in filters.
fasta index --mode=id --output=plasmids.fidx plasmids.fa.gz

# Full FM-index (default): adds exact subsequence containment and --locate.
fasta index --mode=fm --alphabet=dna --sa-sample-rate=32 plasmids.fa.gz

# K-mer Binary Fuse index (default k=31): fast approximate k-mer containment.
fasta index --mode=kmer --k=31 --output=plasmids.k31.fidx plasmids.fa.gz
```

### Find Named Sequences

```sh
# List all sequence IDs (from a FASTA file or an existing .fidx index)
fasta list plasmids.fa.gz
fasta list plasmids.fidx

# Output ID, length, description, and composition columns as TSV or JSON
fasta list --fields=id,len,gc,n-count,desc --sort=len-desc --format=tsv plasmids.fa.gz

# Fast existence check via .fidx
fasta lookup --id=AST0016_000000004532 plasmids.fidx

# Batch check IDs from a file (one ID per line or FASTA headers; supports .gz)
fasta lookup --ids --queries=ids.txt plasmids.fidx

# Extract the full FASTA record(s) from the sequence file
fasta filter --expr='id=AST0016_000000004532' plasmids.fa.gz
fasta filter --expr='id-re=^(ctg1|ctg2)$' --width=80 --output=subset.fa plasmids.fa.gz
```

### Search by Sequence or K-mers

```sh
# Check reverse complement and report hit coordinates (requires --mode=fm with SA samples)
fasta lookup --rc --count --locate --seq=GATTACAGATTACA plasmids.fidx

# Fuzzy k-mer containment (>= 80% of 31-mers)
fasta lookup --min-kmer-frac=0.8 --queries=queries.fa plasmids.k31.fidx
```

### Filter and Summarize FASTA Files

```sh
fasta stats plasmids.fa.gz
fasta stats --format=json --expr='len=>=1000 && gc=<=0.6' plasmids.fa.gz
fasta filter --expr='len=>=5000 && n-frac=<=0.01' --count plasmids.fa.gz
```

---

## `paf` — Alignments and Pairwise ANI

### Summary Statistics & Filtering

```sh
paf stats alignments.paf.gz
paf stats --mapq=20 --format=json alignments.paf.gz

# Keep only primary alignments with >= 95% identity and query present in plasmids.fidx
paf filter --expr='tag=tp:P && identity=>=0.95 && qname-in=plasmids.fidx' \
  --output=primary_hq.paf alignments.paf.gz

# Omit optional tags for faster streaming when only alignment coordinates are needed
paf filter --skip-tags --expr='alen=>=1000 && mapq=>=30' alignments.paf.gz
```

### Compute Pairwise ANI (`paf ani`)

`paf ani` implements 1-to-1 chaining (LIS delta filtering) across two scoring modes:

```sh
# Replicate MobMess paf2ani output (tsv: reference, query, coverage, I_local, I_global)
paf ani --fasta=plasmids.fidx --scoring=paf2ani --ties=input \
  --threads=1 --format=tsv --output=ani.tsv alignments.paf.gz

# MUMmer delta-filter -q -r scoring with deterministic tie breaking
paf ani --fasta=plasmids.fidx --scoring=mummer --ties=ordered \
  --max-overlap=100 --format=ani alignments.paf.gz

# Filter alignments inline and require >= 80% coverage and >= 90% local identity
paf ani --fasta=plasmids.fidx --expr='alen=>=500' \
  --min-coverage=0.8 --min-identity=0.9 --format=json alignments.paf.gz
```

Note: `--fasta` accepts `.fidx`, `.fai`, `.len`, or plain/gzipped FASTA files (used for sequence lengths and missing `1.0` self-diagonals).

---

## `delta` — MUMmer `.delta` Files, PAF Conversion, and ANI

`delta` reads and writes MUMmer `.delta` files (both `NUCMER` and `PROMER`), converts alignments to PAF (matching `paftools.js delta2paf`), and computes pairwise ANI using the same 1-to-1 delta-filter and metric engine as `paf ani`:

```sh
# Summarize alignments in a .delta file
delta stats alignments.delta.gz

# Filter alignments (keeps canonical .delta header and grouped '>' records)
delta filter --expr='identity=>=0.95 && alen=>=500 && rname-in=plasmids.fidx' \
  --output=hq.delta alignments.delta.gz

# Convert MUMmer .delta to PAF with NM:i: and cg:Z: CIGAR tags
delta topaf --output=alignments.paf alignments.delta.gz

# Compute pairwise ANI directly from .delta (lengths come from '>' headers;
# optional --fasta restricts to known sequences and adds 1.0 self-diagonals)
delta ani --scoring=paf2ani --ties=ordered --min-coverage=0.8 \
  --format=tsv --output=ani.tsv alignments.delta.gz

# Verify exact record-set equivalence across huge sharded vs unsharded .delta runs
# with no temporary files (exit 0=match, 1=differ, 2=error). Hashing settings
# (--buckets, --canonical-alignments, --normalize-crlf) come from a saved digest;
# --diff-buckets (Pass 2) needs .delta files on both sides.
delta multiset digest --threads=16 --per-query --output=ref.digest.json mummer_align.delta
delta multiset compare --left-digest=ref.digest.json --right='shards/shard_*_of_16.delta' --threads=16
delta multiset compare --left=mummer_align.delta --right='shards/shard_*.delta' --per-query --diff-buckets=1
```

---

## `ani` — Downstream ANI Tables

`ani` auto-detects output from `fastANI`, `skani`, `BLAST`, `MUMmer`, `Mash`, and `sourmash` (use `--input-format` for ambiguous headerless integer tables):

```sh
ani stats ani.tsv
ani stats --expr='ani=>=95 && qcov=>=80' --format=json ani.tsv

# Filter and normalize any supported ANI format to standard 5-column TSV
ani filter --expr='ani=>=95 && (qcov=>=75 || rcov=>=75)' --normalize \
  --output=hq_ani.tsv ani.tsv

# Compare two large ANI tables (supports fastANI, skani, paf/delta ani TSV, etc.)
ani compare --shards=64 --pairs-out=pair_diffs.tsv minimap2_ani.tsv nucmer_ani.tsv

# Compare two large raw alignment files (PAF vs .delta, PAF vs PAF, or .delta vs .delta)
# using bounded-memory hash sharding on (reference, query)
paf compare --shards=64 --min-bases=500 --pairs-out=align_pairs.tsv \
  alignments.paf.gz nucmer_mummer_align.delta.gz
```

---

## `dedup` — Exact-Sequence Deduplicated MobMess Clusters

`dedup` maps between `seqkit rmdup -s -D` duplicate clusters and their representatives for MobMess runs (supports `.gz` inputs and `.fidx` indexes):

```sh
# 1. Build contig <-> representative map and filter circularity metadata
dedup prep-inputs --duplicates=dups.txt --dedup-fasta=dedup.fa.gz \
  --out-map=rep_map.tsv --circular=circ.tsv --out-circular=dedup_circ.tsv

# 2. Expand MobMess representative outputs (_contigs.txt, _clusters.txt, _systems.txt)
dedup mobmess expand --rep-map=rep_map.tsv --rep-prefix=mobmess_dedup \
  --out-prefix=mobmess_full --circular=circ.tsv

# 3. Look up representative <-> identical copies (optionally annotated with _contigs.txt)
dedup mobmess lookup --rep-map=rep_map.tsv --direction=from-rep --contigs-table=mobmess_full_contigs.txt contig1
```

---

## `graphml` — Graphs, Clusters, Systems, and FASTA Integration

### 1. Build Reusable Binary Indexes (`.gidx`)

GraphML XML files (especially multi-gigabyte contig/cluster graphs) can be parsed once into a compact, CRC-verified binary index `.gidx`.

- By default, `graphml index` auto-detects `cluster` and `contigs` (`|`-separated) on nodes.
- For overlapping attributes such as MobMess plasmid `systems` (`PS1|PS2|PS4`), pass `--cluster-attr=systems --cluster-sep='|'`.

```sh
# Index by sequence clusters (default auto-detected v_cluster / v_contigs)
graphml index --output=clusters.gidx mobmess_cluster_graph.graphml

# Index by overlapping plasmid systems
graphml index --cluster-attr=systems --cluster-sep='|' \
  --output=systems.gidx mobmess_cluster_graph.graphml

# Topology + cluster membership only (smaller .gidx when node/edge attributes are not needed)
graphml index --no-attrs --output=clusters_compact.gidx mobmess_contig_graph.graphml
```

### 2. Aggregate Graph, Cluster, and Contig Size Statistics

`stats` accepts either a `.gidx` index or a raw `.graphml`/`.graphml.gz` stream:

```sh
# Graph topology, components, attribute summaries, cluster sizes, and item multiplicity
graphml stats clusters.gidx

# Include FASTA contig bp quantiles, length bins (<1kb..>=500kb), and within-cluster bp spread
graphml stats --fasta-index=plasmids.fidx clusters.gidx
graphml stats --fasta-index=plasmids.fidx --format=json systems.gidx
```

### 3. Inspect Clusters / Systems and Size Distributions

```sh
# Total number of clusters or systems
graphml clusters --count systems.gidx

# Find all systems/clusters containing a specific contig
graphml clusters --contig=AST0016_000000004532 systems.gidx

# Rank systems by member count or contig bp span/total/ratio (with aggregate spread summary)
graphml clusters --sort=members systems.gidx | head -n 20
graphml clusters --fasta-index=plasmids.fidx --sort=total-bp --summary systems.gidx | head -n 20
graphml clusters --fasta-index=plasmids.fidx --sort=ratio --format=tsv systems.gidx | head -n 20

# Filter clusters by size, type, or arbitrary node expression
graphml clusters --type=backbone --min-size=10 --count clusters.gidx
graphml clusters --expr='attr=cluster_type:backbone && attr=number_of_circular_contigs:>=5' clusters.gidx
```

### 4. Show Members of a Cluster or System

```sh
# List members of cluster 1
graphml members clusters.gidx 1

# Annotate each member with FASTA length & description, plus bp quantiles/N50 and length bins
graphml members --fasta-index=plasmids.fidx --summary --histogram systems.gidx PS577

# Emit only members present in (or missing from) the FASTA index
graphml members --fasta-index=plasmids.fidx --only-in-fasta --format=tsv clusters.gidx 0 1
```

### 5. Query Contigs / Items and Cluster Multiplicity

```sh
# Histogram of how many items belong to K clusters/systems
# (adding --fasta-index includes FASTA sequences belonging to 0 clusters/systems)
graphml items --histogram --fasta-index=plasmids.fidx systems.gidx

# Find contigs belonging to at least N (or exactly N..M) systems/clusters
graphml items --min-clusters=10 systems.gidx
graphml items --min-clusters=3 --max-clusters=3 --fasta-index=plasmids.fidx systems.gidx

# Batch lookup from a list or FASTA file, or resolve every entry in plasmids.fidx
graphml items --queries=contigs.txt --fasta-index=plasmids.fidx systems.gidx
graphml items --from-fasta --fasta-index=plasmids.fidx --summary systems.gidx

# Locate an exact DNA subsequence in an FM-mode .fidx and map hits to systems/clusters
graphml items --fasta-index=plasmids.fidx --seq=ACGTACGTACGT --rc systems.gidx
```

### 6. Graph Neighbors and Subgraph Filtering

```sh
# Inspect incoming/outgoing/both neighbors and degrees for node IDs
graphml neighbors --dir=both clusters.gidx n0 n1

# Filter nodes/edges cleanly (dropping edges whose endpoints were filtered out)
graphml filter --expr='kind=edge || (kind=node && attr=cluster_type:backbone)' \
  --drop-dangling --output=backbones.graphml mobmess_cluster_graph.graphml

# Select nodes whose contig list contains any sequence present in a FASTA index
graphml filter --expr='kind=node && member-in=contigs:subset.fidx' --count clusters.gidx
```

---

## End-to-End Example Workflow

```sh
# 1. Index sequences once for fast ID and length lookups
fasta index --mode=id --output=plasmids.fidx plasmids.fa.gz

# 2. Compute filtered pairwise ANI from minimap2 PAF alignments
paf ani --fasta=plasmids.fidx --expr='alen=>=500' --min-coverage=0.8 \
  --scoring=paf2ani --ties=input --output=ani.tsv alignments.paf.gz

# 3. Summarize resulting ANI table
ani stats ani.tsv

# 4. Index MobMess GraphML outputs by both sequence clusters and plasmid systems
graphml index --output=clusters.gidx mobmess_cluster_graph.graphml
graphml index --cluster-attr=systems --cluster-sep='|' \
  --output=systems.gidx mobmess_cluster_graph.graphml

# 5. Inspect multiplicity, system bp distributions, and a specific system's members
graphml items --histogram --fasta-index=plasmids.fidx systems.gidx
graphml clusters --fasta-index=plasmids.fidx --sort=span --summary systems.gidx | head -n 20
graphml members --fasta-index=plasmids.fidx --summary --histogram systems.gidx PS577
```

