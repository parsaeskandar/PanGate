#!/usr/bin/env python3
"""Write the fixed input for the giraffe-server check.

    requests.reads.txt    reads, reads with a target, bad reads
    requests.anchors.txt  SURJECT_WITH_ANCHORS requests, good and bad

The two files in this folder are frozen: the baseline is the answer to exactly
these requests. This script records how they were made. It writes to OUTDIR,
this folder by default. Needs a vg binary with giraffe-server, and
liftover_ext and bin/sri_build built at the repo root.

The anchors hold GBWT positions, so they are only valid on the graph they were
built for (chrM.gbz). Do not send them to chrM40.gbz.

    python3 make_requests.py /path/to/vg [OUTDIR]
"""
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

from pangate.giraffe_server_middleware import GiraffeServerMiddleware
from pangate.pangenome_middleware import PangenomeMiddleware

VG = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else HERE
IDX = os.path.join(HERE, "indexes")
# The .sri is only needed here, to build the anchors.
SRI = os.path.join(OUT, "chrM.sri")
subprocess.run([os.path.join(ROOT, "bin", "sri_build"), os.path.join(IDX, "chrM.gbz"), SRI], check=True)

# The reads come from haplotypes that are in both graphs (chrM.gbz and chrM40.gbz).
HAP_A = "HG04199#2#JBHDTI010000083.1"
HAP_B = "HG03804#2#JBHIGR010000109.1"
CHM13 = "CHM13#0#chrM"
GRCH38 = "GRCh38#0#chrM"

rng = random.Random(4879)


def path_sequence(name):
    fa = subprocess.run([VG, "paths", "-F", "-x", os.path.join(IDX, "chrM.gbz"), "-Q", name],
                        capture_output=True, text=True, check=True).stdout
    return "".join(l for l in fa.splitlines() if not l.startswith(">"))


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def mutate(s, n):
    s = list(s)
    for i in rng.sample(range(10, len(s) - 10), n):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def random_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


a = path_sequence(HAP_A)
c = path_sequence(CHM13)
q = lambda s: "I" * len(s)

exact = a[3000:3150]
long2k = c[5000:7000]
mism = mutate(a[8000:8150], 3)
rc = revcomp(a[11000:11150])

# (name, sequence, quality) or (name, sequence, quality, target). None = no field.
reads = [
    ("r_exact", exact, q(exact)),
    ("r_exact_rc", rc, q(rc)),
    ("r_noqual", a[4000:4150], None),
    ("r_mism3", mism, q(mism)),
    ("r_del5", a[6000:6075] + a[6080:6155], "I" * 150),
    ("r_ins5", a[9000:9075] + "ACGTA" + a[9075:9145], "I" * 150),
    ("r_long2k", long2k, q(long2k)),
    ("r_long2k_div", mutate(c[9000:11000], 20), "I" * 2000),
    ("r_softclip", a[12000:12100] + random_seq(50), "I" * 150),
    ("r_random", random_seq(150), "I" * 150),
    ("r_short20", a[2000:2020], "I" * 20),
    ("r_withN", a[7000:7070] + "NN" + a[7072:7150], "I" * 150),
    ("r_lower", a[13000:13150].lower(), "I" * 150),
    ("r_lowqual", a[14000:14150], "#" * 150),
    ("r_chimera", a[1000:1075] + a[10000:10075], "I" * 150),
]
targeted = [
    ("t_chm13", exact, q(exact), CHM13),
    ("t_grch38_noqual", a[5000:5150], "", GRCH38),
    ("t_long_chm13", long2k, q(long2k), CHM13),
    ("t_rc_chm13", revcomp(exact), q(exact), CHM13),
    ("t_rc_grch38", rc, q(rc), GRCH38),
    ("t_not_indexed", exact, q(exact), HAP_B),
    ("t_unknown", exact, q(exact), "no_such_path"),
    ("t_random", random_seq(150), "I" * 150, CHM13),
]


def line(read):
    return "\t".join(f for f in read if f is not None) + "\n"


out = []
out += [line(r) for r in reads[:6]]
out.append("PROCESS_BATCH\n")
out += [line(r) for r in reads[6:]]
out.append(a[15000:15150] + "\n")          # a bare sequence, named read_0 by the server
out.append("PROCESS_BATCH\n")
out += [line(r) for r in targeted]
out.append("PROCESS_BATCH\n")

# Bad reads.
out.append("e_empty_seq\t\tIIII\n")
out.append("e_bad_seq\tACGTXZACGT\tIIIIIIIIII\n")
out.append("e_bad_qual\tACGTACGTAC\tIIII IIIII\n")
out.append("e_qual_len\tACGTACGTAC\tIIII\n")
out.append("e_five_fields\tACGTACGTAC\tIIIIIIIIII\t" + CHM13 + "\textra\n")
out.append("HELLO\n")
out.append("\n")
out.append("PROCESS_BATCH\n")

with open(os.path.join(OUT, "requests.reads.txt"), "w") as f:
    f.writelines(out)
print(f"wrote requests.reads.txt: {sum(l.count(chr(10)) for l in out)} lines")
out = []

# Anchored surjections. Map on the full graph, build the anchors with
# liftover_ext, and freeze the request text.
mw = PangenomeMiddleware.from_paths(
    vg_binary=VG, gbz=os.path.join(IDX, "chrM.gbz"),
    minimizer=os.path.join(IDX, "chrM.sr.min"), distance=os.path.join(IDX, "chrM.dist"),
    zipcodes=os.path.join(IDX, "chrM.sr.zipcodes"),
    sri=SRI,
    threads=2, max_multimaps=1)
try:
    mw.wait_until_ready()

    def block(name, seq, target, path_len=None):
        gaf = mw.map_reads([(name, seq, q(seq))])[0][0]
        # The middleware renames reads. Put our name back.
        gaf = name + gaf[gaf.index("\t"):]
        anchors, length, status = mw.build_surject_anchors(gaf, target)
        assert anchors, (name, target, status)
        text = GiraffeServerMiddleware._surject_block(
            name, gaf, anchors, target, length if path_len is None else path_len)
        return text, gaf, anchors, length

    for name, seq, target in [
        ("sa_exact_chm13", exact, CHM13),
        ("sa_exact_grch38", exact, GRCH38),
        ("sa_exact_hap", exact, HAP_B),
        ("sa_long_chm13", long2k, CHM13),
        ("sa_mism_chm13", mism, CHM13),
        ("sa_rc_grch38", rc, GRCH38),
    ]:
        out.append(block(name, seq, target)[0])
    # Path length 0: the server has to find it.
    out.append(block("sa_pathlen0", exact, CHM13, path_len=0)[0])

    good, gaf, anchors, length = block("sa_tmp", exact, CHM13)
    lines = good.splitlines(keepends=True)
    header = lines[0].rstrip("\n").split("\t")
    body = lines[1:]
    rename = lambda name: [l.replace("sa_tmp", name) for l in body]

    def bad(name, hdr, bdy=None):
        out.append("\t".join(hdr) + "\n")
        out.extend(rename(name) if bdy is None else bdy)

    # Wrong number of header fields. The server cannot skip the body here, so
    # the header is sent alone.
    bad("sa_bad_fields", ["SURJECT_WITH_ANCHORS", "sa_bad_fields", CHM13, header[3]], [])
    # Anchor count is not a number. Same: header alone.
    bad("sa_bad_count", ["SURJECT_WITH_ANCHORS", "sa_bad_count", CHM13, header[3], "many"], [])
    bad("sa_bad_pathlen", ["SURJECT_WITH_ANCHORS", "sa_bad_pathlen", CHM13, "long", header[4]])
    # One anchor line with 5 fields.
    short = rename("sa_bad_anchor")
    short[0] = "\t".join(short[0].rstrip("\n").split("\t")[:5]) + "\n"
    bad("sa_bad_anchor", ["SURJECT_WITH_ANCHORS", "sa_bad_anchor", CHM13, header[3], header[4]], short)
    bad("sa_unknown_target", ["SURJECT_WITH_ANCHORS", "sa_unknown_target", "no_such_path", header[3], header[4]])
    # No anchors at all.
    bad("sa_zero_anchors", ["SURJECT_WITH_ANCHORS", "sa_zero_anchors", CHM13, header[3], "0"],
        [rename("sa_zero_anchors")[-1]])
    # The GAF line is not GAF.
    bad("sa_bad_gaf", ["SURJECT_WITH_ANCHORS", "sa_bad_gaf", CHM13, header[3], header[4]],
        rename("sa_bad_gaf")[:-1] + ["this is not a GAF line\n"])
finally:
    mw.close()

# One more read after the bad requests, to show the server is still answering.
out.append(line(("r_last", a[500:650], "I" * 150)))
out.append("PROCESS_BATCH\n")

with open(os.path.join(OUT, "requests.anchors.txt"), "w") as f:
    f.writelines(out)
print(f"wrote requests.anchors.txt: {sum(l.count(chr(10)) for l in out)} lines")
