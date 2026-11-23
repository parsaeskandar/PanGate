#!/usr/bin/env python3
"""Sort giraffe-server frames by read name, so two runs can be diffed.

Anchored surjections run on worker threads and their frames come out in any
order. Lines before the first frame (the GAF header) stay on top. Any line that
is not in a frame is kept and marked, so it shows up in the diff.

    python3 frames.py < server.stdout > sorted.out
"""
import sys

lines = sys.stdin.read().split("\n")
if lines and lines[-1] == "":
    lines.pop()

head, frames, i = [], [], 0
while i < len(lines):
    f = lines[i].split("\t")
    # READ <name> <n> or ERROR <name> <message>.
    if f[0] == "READ" and len(f) == 3 and f[2].isdigit():
        n = int(f[2])
        frames.append((f[1], lines[i:i + 1 + n]))
        i += 1 + n
    elif f[0] == "ERROR" and len(f) >= 2:
        frames.append((f[1], [lines[i]]))
        i += 1
    elif not frames:
        head.append(lines[i])
        i += 1
    else:
        frames.append(("", ["STRAY\t" + lines[i]]))
        i += 1

frames.sort(key=lambda fr: fr[0])
for l in head:
    print(l)
for _, body in frames:
    for l in body:
        print(l)
