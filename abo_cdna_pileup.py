"""List every coding position where reads in a BAM differ from NG_006669.1, with c. numbering."""
import re, subprocess, sys
from collections import Counter

CDS = [(2445, 2472), (15481, 15550), (16276, 16332), (17784, 17831),
       (19532, 19567), (20125, 20259), (21312, 22002)]  # NG_006669.1, 1-based, from GenBank
g2c = {}
c = 0
for s, e in CDS:
    for g in range(s, e + 1):
        c += 1
        g2c[g] = c

regions = " ".join(f"NG_006669.1:{s}-{e}" for s, e in CDS)
BAM = sys.argv[1]
out = subprocess.run(
    f"for r in {regions}; do samtools mpileup -Q 0 -B -d 1000 -f NG_006669.1.fa -r $r {BAM} 2>/dev/null; done",
    shell=True, capture_output=True, text=True).stdout

for line in out.splitlines():
    chrom, pos, ref, depth, bases, _ = line.split("\t")[:6]
    pos, depth = int(pos), int(depth)
    calls = Counter()
    i = 0
    while i < len(bases):
        ch = bases[i]
        if ch == "^": i += 2; continue
        if ch == "$": i += 1; continue
        if ch in "+-":
            m = re.match(r"(\d+)", bases[i + 1:])
            n = int(m.group(1)); seq = bases[i + 1 + len(m.group(1)): i + 1 + len(m.group(1)) + n]
            calls[f"{'ins' if ch == '+' else 'del'}{seq.upper()}"] += 1
            i += 1 + len(m.group(1)) + n; continue
        if ch in ".,": calls["ref"] += 1
        elif ch.upper() in "ACGT": calls[ch.upper()] += 1
        i += 1
    alt = [(k, v) for k, v in calls.items() if k != "ref" and v / max(depth, 1) >= 0.2]
    for k, v in alt:
        cpos = g2c[pos]
        if k.startswith("del"):
            name = f"c.{cpos + 1}del{k[3:]}" if len(k) == 4 else f"c.{cpos + 1}_{cpos + len(k) - 3}del{k[3:]}"
        elif k.startswith("ins"):
            name = f"c.{cpos}_{cpos + 1}ins{k[3:]}"
        else:
            name = f"c.{cpos}{ref.upper()}>{k}"
        print(f"{name:18s} NG_006669.1:{pos:<6d} {v:3d}/{depth:<3d} reads ({v / depth:.0%})")
