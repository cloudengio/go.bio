import random, sys
# Synthetic PAF with many ties: blocks on a coarse grid with repeated spans
# and matches, so that tie-breaking decides which blocks the delta filter keeps.
rnd = random.Random(20261202)
lens = {}
lines = []
for p in range(300):
    q, r = f"q{p % 60}", f"r{p % 23}"
    qlen, rlen = 5000, 6000
    lens[q], lens[r] = qlen, rlen
    for _ in range(rnd.randint(1, 25)):
        qs, rs = 50 * rnd.randint(0, 80), 50 * rnd.randint(0, 100)
        l = 50 * rnd.randint(1, 8)
        qs, rs = min(qs, qlen - l), min(rs, rlen - l)
        m = l - rnd.choice([0, 0, 1, 2, 5])
        tags = ["tp:A:P"]
        if rnd.random() < 0.3:
            tags.append(f"de:f:{rnd.choice([0, 0.01, 0.02]):g}")
        lines.append("\t".join(map(str, [q, qlen, qs, qs + l, rnd.choice("+-"), r, rlen, rs, rs + l, m, l, 60] + tags)))
rnd.shuffle(lines)
open(sys.argv[1], "w").write("\n".join(lines) + "\n")
open(sys.argv[2], "w").write("".join(f"{k}\t{v}\n" for k, v in sorted(lens.items())))
