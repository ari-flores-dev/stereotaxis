#!/usr/bin/env python3
"""Make a deliberately misaligned copy of a NRRD image, for testing registration.

Only the header changes (direction and origin), so no voxels are resampled and
the ground truth is exact: every point p of the original lands at R p + t.

    scripts/misalign_nrrd.py data/slicer/CT-brain.nrrd /tmp/CT-moved.nrrd \
        --rot 8 -5 12 --trans 10 -15 7

Rotation is in degrees about LPS x, y, z, applied as Rz * Ry * Rx (the same
convention stx-register prints). Then register and compare:

    build/stx-register data/slicer/MR-brain-T1.nrrd /tmp/CT-moved.nrrd

The printed rotation should come back close to (8, -5, 12). The translation
also absorbs the small pre-existing CT/MR offset and the rotation centre.
"""
import argparse
import math
import re


def rotation(ax, ay, az):
    cx, sx = math.cos(ax), math.sin(ax)
    cy, sy = math.cos(ay), math.sin(ay)
    cz, sz = math.cos(az), math.sin(az)
    rx = [[1, 0, 0], [0, cx, -sx], [0, sx, cx]]
    ry = [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]
    rz = [[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]

    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    return mm(rz, mm(ry, rx))


def parse_vec(s):
    return [float(x) for x in s.strip().strip("()").split(",")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--rot", nargs=3, type=float, default=[8, -5, 12], metavar=("RX", "RY", "RZ"))
    ap.add_argument("--trans", nargs=3, type=float, default=[10, -15, 7], metavar=("TX", "TY", "TZ"))
    a = ap.parse_args()

    data = open(a.src, "rb").read()
    end = data.find(b"\n\n")
    if not data.startswith(b"NRRD") or end < 0:
        raise SystemExit("not an attached-data NRRD file")
    header, body = data[: end + 2].decode("latin-1"), data[end + 2 :]
    if "data file:" in header:
        raise SystemExit("detached-data NRRD (.nhdr) is not supported")

    r = rotation(*(math.radians(x) for x in a.rot))
    apply = lambda v: [sum(r[i][k] * v[k] for k in range(3)) for i in range(3)]

    m = re.search(r"space directions: (.*)\n", header)
    dirs = re.findall(r"\([^)]*\)", m.group(1))
    new_dirs = " ".join("(%r,%r,%r)" % tuple(apply(parse_vec(d))) for d in dirs)
    header = header.replace(m.group(0), "space directions: " + new_dirs + "\n")

    m = re.search(r"space origin: (.*)\n", header)
    o = apply(parse_vec(m.group(1)))
    o = [o[i] + a.trans[i] for i in range(3)]
    header = header.replace(m.group(0), "space origin: (%r,%r,%r)\n" % tuple(o))

    open(a.dst, "wb").write(header.encode("latin-1") + body)
    print("wrote", a.dst, "rotation", a.rot, "deg, translation", a.trans, "mm")


if __name__ == "__main__":
    main()
