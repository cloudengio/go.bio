#!/usr/bin/env python3
"""Companion mapping tool for exact-sequence deduplicated MobMess runs.

Provides utilities to:
  1. `prep-inputs`: Build a flat contig <-> representative mapping table and
     filter circularity metadata for the deduplicated FASTA representatives.
  2. `expand`: Expand MobMess outputs (_contigs.txt, _clusters.txt, _systems.txt)
     from deduplicated representatives back to all original contigs.
  3. `lookup`: Map contig IDs back and forth between original contigs and their
     representatives (optionally annotated with MobMess cluster/system info).
"""

import argparse
import os
import sys
from collections import defaultdict


def load_duplicates(dup_path):
    """Parse `seqkit rmdup -s -D` output into representative <-> members dicts.

    `seqkit rmdup -s -D` format (tab-separated):
        <count>\t<rep_id>, <dup_1>, <dup_2>, ...
    """
    rep_to_members = {}
    contig_to_rep = {}
    with open(dup_path, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.rstrip('\r\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            members = [m.strip() for m in parts[1].split(',') if m.strip()]
            if not members:
                continue
            rep = members[0]
            rep_to_members[rep] = members
            for m in members:
                contig_to_rep[m] = rep
    return rep_to_members, contig_to_rep


def load_rep_map(map_path):
    """Load a flat <prefix>_rep_map.tsv (contig, representative, group_size)."""
    rep_to_members = defaultdict(list)
    contig_to_rep = {}
    with open(map_path, 'r') as f:
        header = f.readline()
        for line in f:
            line = line.rstrip('\r\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            contig, rep = parts[0], parts[1]
            contig_to_rep[contig] = rep
            rep_to_members[rep].append(contig)
    return dict(rep_to_members), contig_to_rep


def load_mapping(duplicates=None, rep_map=None):
    if duplicates:
        return load_duplicates(duplicates)
    if rep_map:
        return load_rep_map(rep_map)
    raise ValueError("Must specify either --duplicates or --rep-map")


def load_circular(circ_path):
    """Load 2-column tab-separated circularity file (contig -> '0'/'1')."""
    circ = {}
    with open(circ_path, 'r') as f:
        for line in f:
            line = line.rstrip('\r\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                circ[parts[0]] = parts[1]
    return circ


def read_fasta_ids(fasta_path):
    """Read sequence IDs from a FASTA file."""
    ids = []
    with open(fasta_path, 'r') as f:
        for line in f:
            if line.startswith('>'):
                ids.append(line[1:].strip().split()[0])
    return ids


def cmd_prep_inputs(args):
    rep_to_members, contig_to_rep = load_duplicates(args.duplicates)
    rep_ids = read_fasta_ids(args.dedup_fasta)

    # 1. Write flat rep_map.tsv covering all sequences (unique + duplicate groups)
    with open(args.out_map, 'w') as out:
        out.write("contig\trepresentative\tgroup_size\n")
        for rep in rep_ids:
            members = rep_to_members.get(rep, [rep])
            gsize = len(members)
            for m in members:
                out.write(f"{m}\t{rep}\t{gsize}\n")

    # 2. Filter circularity file to deduplicated representatives
    if args.circular and args.out_circular:
        circ = load_circular(args.circular)
        with open(args.out_circular, 'w') as out:
            for rep in rep_ids:
                members = rep_to_members.get(rep, [rep])
                # Use '1' if any identical copy was marked circular, else representative's value (default '0')
                vals = [circ[m] for m in members if m in circ]
                val = '1' if '1' in vals else (vals[0] if vals else '0')
                out.write(f"{rep}\t{val}\n")

    n_total = sum(len(rep_to_members.get(r, [r])) for r in rep_ids)
    print(f"[map_dedup] Wrote mapping for {n_total:,} contigs -> {len(rep_ids):,} representatives to {args.out_map}")
    if args.circular and args.out_circular:
        print(f"[map_dedup] Wrote deduplicated circularity file to {args.out_circular}")


def expand_pipe_plasmids(pipe_str, rep_to_members):
    """Expand a '|'-delimited list of representative contig IDs into all identical copies."""
    if not pipe_str:
        return [], ""
    expanded = []
    seen = set()
    for token in pipe_str.split('|'):
        token = token.strip()
        if not token:
            continue
        for m in rep_to_members.get(token, [token]):
            if m not in seen:
                seen.add(m)
                expanded.append(m)
    expanded.sort()
    return expanded, '|'.join(expanded)


def cmd_expand(args):
    rep_to_members, _ = load_mapping(args.duplicates, args.rep_map)
    circ = load_circular(args.circular) if args.circular else {}

    rep_contigs_path = f"{args.rep_prefix}_contigs.txt"
    rep_systems_path = f"{args.rep_prefix}_systems.txt"

    out_contigs_path = f"{args.out_prefix}_contigs.txt"
    out_clusters_path = f"{args.out_prefix}_clusters.txt"
    out_systems_path = f"{args.out_prefix}_systems.txt"

    # 1. Expand _contigs.txt (and _clusters.txt)
    if not os.path.exists(rep_contigs_path):
        sys.exit(f"ERROR: Missing representative contigs file: {rep_contigs_path}")

    rep_count = 0
    expanded_count = 0
    with open(rep_contigs_path, 'r') as fin, \
         open(out_contigs_path, 'w') as fout_c, \
         open(out_clusters_path, 'w') as fout_cl:
        header = fin.readline()
        fout_c.write(header)
        fout_cl.write(header)
        for line in fin:
            line = line.rstrip('\r\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 6:
                parts += [''] * (6 - len(parts))
            rep_contig, cluster, cluster_type, rep_circ, rep_central, systems = parts[:6]
            rep_count += 1
            members = rep_to_members.get(rep_contig, [rep_contig])
            for m in members:
                m_circ = circ.get(m, rep_circ)
                row = f"{m}\t{cluster}\t{cluster_type}\t{m_circ}\t{rep_central}\t{systems}\n"
                fout_c.write(row)
                fout_cl.write(row)
                expanded_count += 1

    print(f"[map_dedup] Expanded {rep_count:,} representative rows -> {expanded_count:,} contig rows:")
    print(f"  - {out_contigs_path}")
    print(f"  - {out_clusters_path}")

    # 2. Expand _systems.txt
    if os.path.exists(rep_systems_path):
        sys_rows = 0
        with open(rep_systems_path, 'r') as fin, open(out_systems_path, 'w') as fout:
            header = fin.readline()
            fout.write(header)
            for line in fin:
                line = line.rstrip('\r\n')
                if not line:
                    continue
                parts = line.split('\t')
                if len(parts) < 8:
                    parts += [''] * (8 - len(parts))
                (sys_name, bb_cluster, n_bb, bb_plasmids,
                 comp_clusters, n_comp_cl, n_comp_pl, comp_plasmids) = parts[:8]

                exp_bb, exp_bb_str = expand_pipe_plasmids(bb_plasmids, rep_to_members)
                exp_comp, exp_comp_str = expand_pipe_plasmids(comp_plasmids, rep_to_members)

                out_row = "\t".join([
                    sys_name,
                    bb_cluster,
                    str(len(exp_bb)),
                    exp_bb_str,
                    comp_clusters,
                    n_comp_cl,
                    str(len(exp_comp)),
                    exp_comp_str,
                ]) + "\n"
                fout.write(out_row)
                sys_rows += 1
        print(f"  - {out_systems_path} ({sys_rows:,} plasmid systems updated)")


def load_contigs_info(contigs_path):
    """Load cluster/type/systems info from a MobMess _contigs.txt file."""
    info = {}
    with open(contigs_path, 'r') as f:
        f.readline()
        for line in f:
            parts = line.rstrip('\r\n').split('\t')
            if len(parts) >= 2:
                info[parts[0]] = {
                    'cluster': parts[1],
                    'cluster_type': parts[2] if len(parts) > 2 else '',
                    'systems': parts[5] if len(parts) > 5 else '',
                }
    return info


def cmd_lookup(args):
    rep_to_members, contig_to_rep = load_mapping(args.duplicates, args.rep_map)
    contigs_info = load_contigs_info(args.contigs_table) if args.contigs_table else {}

    queries = []
    if args.contigs:
        for c in args.contigs:
            queries.extend([x.strip() for x in c.split(',') if x.strip()])
    if args.file:
        with open(args.file, 'r') as f:
            for line in f:
                tok = line.strip()
                if tok:
                    queries.append(tok)
    if not queries and not sys.stdin.isatty():
        for line in sys.stdin:
            tok = line.strip()
            if tok:
                queries.append(tok)

    if not queries:
        sys.exit("ERROR: Provide contig IDs via --contigs, --file, or stdin.")

    if args.direction == 'to-rep':
        header = ["query_contig", "representative_contig", "group_size"]
        if contigs_info:
            header += ["cluster", "cluster_type", "systems"]
        print("\t".join(header))
        for q in queries:
            rep = contig_to_rep.get(q, q)
            gsize = len(rep_to_members.get(rep, [rep]))
            row = [q, rep, str(gsize)]
            if contigs_info:
                meta = contigs_info.get(rep) or contigs_info.get(q) or {}
                row += [meta.get('cluster', ''), meta.get('cluster_type', ''), meta.get('systems', '')]
            print("\t".join(row))
    else:
        header = ["query_contig", "representative_contig", "identical_contig", "group_size"]
        if contigs_info:
            header += ["cluster", "cluster_type", "systems"]
        print("\t".join(header))
        for q in queries:
            rep = contig_to_rep.get(q, q)
            members = rep_to_members.get(rep, [rep])
            gsize = len(members)
            for m in members:
                row = [q, rep, m, str(gsize)]
                if contigs_info:
                    meta = contigs_info.get(m) or contigs_info.get(rep) or {}
                    row += [meta.get('cluster', ''), meta.get('cluster_type', ''), meta.get('systems', '')]
                print("\t".join(row))


def main():
    parser = argparse.ArgumentParser(
        description="Map between identical contig clusters and their representatives."
    )
    sub = parser.add_subparsers(dest='command', required=True)

    # prep-inputs
    p_prep = sub.add_parser('prep-inputs', help="Build rep map and filter circularity file.")
    p_prep.add_argument('--duplicates', required=True, help="seqkit rmdup -s -D output file")
    p_prep.add_argument('--dedup-fasta', required=True, help="Deduplicated FASTA file")
    p_prep.add_argument('--out-map', required=True, help="Output TSV map (contig -> representative)")
    p_prep.add_argument('--circular', help="Original circularity TSV file")
    p_prep.add_argument('--out-circular', help="Filtered circularity TSV file for dedup FASTA")
    p_prep.set_defaults(func=cmd_prep_inputs)

    # expand
    p_exp = sub.add_parser('expand', help="Expand MobMess representative outputs to all contigs.")
    p_exp.add_argument('--duplicates', help="seqkit rmdup -s -D output file")
    p_exp.add_argument('--rep-map', help="Flat rep_map.tsv file (alternative to --duplicates)")
    p_exp.add_argument('--rep-prefix', required=True, help="Input MobMess prefix from dedup run")
    p_exp.add_argument('--out-prefix', required=True, help="Output MobMess prefix for expanded run")
    p_exp.add_argument('--circular', help="Original circularity TSV to preserve per-contig circularity")
    p_exp.set_defaults(func=cmd_expand)

    # lookup
    p_look = sub.add_parser('lookup', help="Map contig IDs to/from their representatives.")
    p_look.add_argument('--duplicates', help="seqkit rmdup -s -D output file")
    p_look.add_argument('--rep-map', help="Flat rep_map.tsv file (alternative to --duplicates)")
    p_look.add_argument('--direction', choices=['to-rep', 'from-rep'], default='to-rep',
                        help="'to-rep': contig -> representative; 'from-rep': contig/rep -> all identical copies")
    p_look.add_argument('--contigs', nargs='+', help="One or more contig IDs (space or comma separated)")
    p_look.add_argument('--file', help="File with one contig ID per line")
    p_look.add_argument('--contigs-table', help="Optional MobMess _contigs.txt to include cluster/system info")
    p_look.set_defaults(func=cmd_lookup)

    args = parser.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
