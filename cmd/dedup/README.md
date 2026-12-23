# [cloudeng.io/bio/cmd/dedup](https://pkg.go.dev/cloudeng.io/bio/cmd/dedup?tab=doc)


Usage of `dedup`

    map between identical contig clusters and their representatives

    prep-inputs - build a flat contig-to-representative map, and filter circularity metadata, for a FASTA file with duplicate sequences removed
        mobmess - MobMess commands that use the map written by prep-inputs: expand MobMess outputs from representatives to all contigs, and look up contigs and their representatives

Command `dedup` maps between clusters of contigs with identical sequences, as
reported by seqkit rmdup -s -D, and their representatives, for MobMess runs.
It replaces map_dedup_clusters.py, whose prep-inputs, expand and lookup
subcommands are prep-inputs, mobmess expand and mobmess lookup here.


