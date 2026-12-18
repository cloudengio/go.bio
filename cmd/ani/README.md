# [cloudeng.io/bio/cmd/ani](https://pkg.go.dev/cloudeng.io/bio/cmd/ani?tab=doc)


Usage of `ani`

    filter, compare, and compute statistics on ANI alignment files

      filter - filter records in an ANI file using a boolean expression
     compare - compare two ANI tables and summarize pair overlap and metric agreement
       stats - compute summary statistics for an ANI file
    operands - list available filter operands

Command `ani` provides subcommands to filter and compute statistics on ANI
(Average Nucleotide Identity) files from tools such as fastANI, skani,
BLAST/MUMmer, Mash, and sourmash.

By default '`ani` filter' writes the input's leading comment and header lines
followed by the matching records, unchanged, so that its output is in the
same format as its input; --normalize instead writes a common tab-separated
table. With --input-format=auto (the default), a headerless 5-column table
whose last two columns are integers no greater than 100 is rejected as
ambiguous, since it may be either fastANI output or a BLAST/MUMmer table
with integer alignment fractions; specify the format explicitly for such
input.


