#!/usr/bin/env python3
"""Regions to slice a long-read BAM to, for `run --bam` on a laptop (BED, merged).

From a single-mode autocurate.decisions.tsv and the assembly's .fai:
  copy pairs     gaps with a copy on both sides (close_gap / gap_copy), contig-end overlaps
                 (overlap / flag_overlap), candidate haplotigs whose sequence aligns in order to
                 their partner: both copies, plus `--flank` on each side (background
                 heterozygosity, and room for the copy's end to be found by the reads);
  junctions      cuts and both ends of every join, +- `--junction`;
  controls       the middle `--control` bp of the `--controls` largest scaffolds (ordinary
                 sequence, for the diploid depth);
  extra          `--extra NAME:START-END` (repeatable), regions a curator wants read evidence for.
`--minus OLD.bed` prints only what OLD.bed does not cover yet (to slice the difference and merge
it into the BAM already sliced).

    python3 tools/bam_regions.py OUT/autocurate.decisions.tsv ASM.fa.fai > regions.bed
    samtools view -b -L regions.bed -o candidates.bam full.bam && samtools index candidates.bam
    python3 tools/bam_regions.py OUT/autocurate.decisions.tsv ASM.fa.fai --minus regions.bed > more.bed
"""
import argparse
import csv
import re
import sys


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("decisions")
    p.add_argument("fai")
    p.add_argument("--flank", type=int, default=500_000)
    p.add_argument("--junction", type=int, default=200_000)
    p.add_argument("--controls", type=int, default=3)
    p.add_argument("--control", type=int, default=2_000_000)
    p.add_argument("--min-haplotig", type=int, default=100_000, help="candidate haplotigs at least this long [100000]")
    p.add_argument("--extra", action="append", default=[], metavar="NAME:START-END",
                   help="another region (bp, 1-based or 0-based alike; repeatable)")
    p.add_argument("--minus", metavar="BED", help="leave out what this BED covers")
    a = p.parse_args(argv)
    lens = {}
    for line in open(a.fai):
        c = line.split("\t")
        lens[c[0]] = int(c[1])
    reg = []                                         # (name, start, end, why)

    def add(name, s, e, why):
        if name in lens:
            reg.append((name, max(0, int(s)), min(lens[name], int(e)), why))

    rows = list(csv.DictReader(open(a.decisions), delimiter="\t"))
    if "action" not in rows[0] or "target_bp" not in rows[0]:
        sys.exit("error: needs a single-mode decisions.tsv (columns action, target_bp)")
    F, J = a.flank, a.junction
    for r in rows:
        act, sc, ev = r["action"], r["scaffold"], r["evidence"]
        tbp, L = int(r["target_bp"] or 0), int(r["length_bp"] or 0)
        if act in ("close_gap", "gap_copy"):
            add(sc, tbp - 1.3 * L - F, tbp + L + F, "gap copy")
        elif act in ("overlap", "flag_overlap"):
            m = re.match(r"(\S+) (start|end) is another copy of (\S+) (start|end)", ev)
            if m:
                for nm, side in ((m.group(1), m.group(2)), (m.group(3), m.group(4))):
                    w = 1.1 * L + F
                    add(nm, 0, w, "overlap") if side == "start" else add(nm, lens.get(nm, 0) - w, lens.get(nm, 0), "overlap")
        elif act in ("cut", "flag_cut"):
            add(sc, tbp - J, tbp + J, "cut")
        elif act in ("join", "flag_join"):
            for nm, side, mb in re.findall(r"(\S+) (start|end) \(([\d.]+) Mb\)", ev):
                x = float(mb) * 1e6
                add(nm, x - J, x + J, "join end")
        if "aligns in order to" in ev and L >= a.min_haplotig and act not in ("close_gap", "gap_copy"):
            m = re.search(r" at (\S+):(\d+)", ev)
            if m:
                pbp = int(m.group(2))
                add(sc, 0, lens.get(sc, 0), "candidate haplotig")
                add(m.group(1), pbp - 1.2 * L - F, pbp + 1.2 * L + F, "haplotig partner")
    for x in a.extra:
        m = re.match(r"^(.+):([\d,_.]+)-([\d,_.]+)$", x)
        if not m:
            sys.exit(f"error: --extra {x!r}: expected NAME:START-END")
        num = lambda t: int(float(t.replace(",", "").replace("_", "")))
        if m.group(1) not in lens:
            sys.exit(f"error: --extra {x!r}: {m.group(1)} is not in the .fai")
        add(m.group(1), num(m.group(2)), num(m.group(3)), "extra")
    for nm, ln in sorted(lens.items(), key=lambda x: -x[1])[:a.controls]:
        add(nm, ln // 2 - a.control // 2, ln // 2 + a.control // 2, "control")
    # merge
    out = []
    for nm, s, e, why in sorted(reg):
        if out and out[-1][0] == nm and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
            out[-1][3].add(why)
        else:
            out.append([nm, s, e, {why}])
    if a.minus:                                     # what the old BED already covers goes
        old = {}
        for line in open(a.minus):
            c = line.split("\t")
            if len(c) >= 3 and not line.startswith(("#", "track")):
                old.setdefault(c[0], []).append((int(c[1]), int(c[2])))
        rest = []
        for nm, s0, e0, why in out:
            pieces = [(s0, e0)]
            for os_, oe in sorted(old.get(nm, [])):
                pieces = [q for ps, pe in pieces for q in ((ps, min(pe, os_)), (max(ps, oe), pe)) if q[1] > q[0]]
            rest += [[nm, ps, pe, why] for ps, pe in pieces if pe - ps >= 1000]
        out = rest
    order = {n: i for i, n in enumerate(lens)}
    out.sort(key=lambda x: (order[x[0]], x[1]))
    for nm, s, e, why in out:
        print(f"{nm}\t{s}\t{e}\t{','.join(sorted(why)).replace(' ', '_')}")
    tot = sum(e - s for _, s, e, _ in out)
    print(f"{len(out)} regions, {tot / 1e6:.1f} Mb of {sum(lens.values()) / 1e6:.0f} Mb", file=sys.stderr)


if __name__ == "__main__":
    main()
