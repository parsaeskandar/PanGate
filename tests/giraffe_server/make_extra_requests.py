#!/usr/bin/env python3
"""Write requests.extra.txt: anchored requests that are wrong in ways the server must survive.

Each one is a copy of the good request sa_exact_chm13 from requests.anchors.txt
with one thing changed, so this needs no vg and gives the same file every time.

    python3 make_extra_requests.py
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))

blocks, cur, last_read = {}, None, None
for line in open(os.path.join(HERE, "requests.anchors.txt")):
    if line.startswith("SURJECT_WITH_ANCHORS\t"):
        cur = line.split("\t")[1]
        blocks[cur] = []
    elif line.startswith("r_last\t"):
        last_read = line
        cur = None
    if cur:
        blocks[cur].append(line.rstrip("\n").split("\t"))


def variant(name, header=None, anchor=None, gaf=None):
    """sa_exact_chm13 under a new name, with its header, second anchor or GAF line changed."""
    lines = [list(fields) for fields in blocks["sa_exact_chm13"]]
    lines[0][1] = name
    lines[-1][0] = name
    if header:
        header(lines[0])
    if anchor:
        anchor(lines[2])
    if gaf:
        gaf(lines[-1])
    return "".join("\t".join(fields) + "\n" for fields in lines)


def gaf_bad_node(g):
    # GAF column 6 is the path, like >12>13. Change its first node.
    g[5] = g[5][0] + "999999999999" + g[5][1:].lstrip("0123456789")


def gaf_path_name(g):
    g[5] = "CHM13#0#chrM"


def gaf_range(g):
    g[8] = "99999999"


def anchor_offset(a):
    # The offset of the anchor's last step, one base off.
    a[5] = str(int(a[5]) + 1)


def anchor_node(a):
    # Both steps on a GBWT node that the graph does not have.
    a[0] = a[2] = "999999999998"


def other_target(h):
    h[2] = "GRCh38#0#chrM"


out = [
    variant("sa_gaf_bad_node", gaf=gaf_bad_node),
    variant("sa_gaf_path_name", gaf=gaf_path_name),
    variant("sa_gaf_range", gaf=gaf_range),
    variant("sa_anchor_offset", anchor=anchor_offset),
    variant("sa_anchor_node", anchor=anchor_node),
    variant("sa_other_target", header=other_target),
    # One more read, to show the server is still answering.
    last_read.replace("r_last", "r_after_extra", 1),
    "PROCESS_BATCH\n",
]
with open(os.path.join(HERE, "requests.extra.txt"), "w") as f:
    f.writelines(out)
print(f"wrote requests.extra.txt: {sum(l.count(chr(10)) for l in out)} lines")
