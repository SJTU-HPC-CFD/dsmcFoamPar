#!/usr/bin/env python3
"""Cell-numbering locality metrics of an OpenFOAM polyMesh (ASCII owner/neighbour).

Usage:  python3 -I mesh_numbering_locality.py <case>/constant/polyMesh

Prints the distribution of |owner - neighbour| over internal faces, the share of
"far" faces, the share of cells that have at least one far neighbour, and (when
cellLevel is present and still matches the numbering) the same per refinement
level.  Read-only; used before/after renumberMesh (plan R, 2026-11-18).
"""
import sys
import os
import numpy as np


def read_label_list(path):
    data = open(path, "rb").read()
    start = data.index(b"\n(", data.index(b"}"))
    end = data.rindex(b")")
    return np.array(data[start + 2:end].split(), dtype=np.int64)


def main():
    poly = sys.argv[1]
    neighbour = read_label_list(os.path.join(poly, "neighbour"))
    owner = read_label_list(os.path.join(poly, "owner"))[:len(neighbour)]
    dist = np.abs(neighbour - owner)
    n_cells = int(max(owner.max(), neighbour.max())) + 1

    print("nCells %d nInternalFaces %d" % (n_cells, len(neighbour)))
    for q in (10, 25, 50, 75, 90, 99):
        print("  |own-nei| p%-2d = %d" % (q, int(np.percentile(dist, q))))
    print("  mean = %.1f  max(bandwidth) = %d" % (dist.mean(), int(dist.max())))
    print("  faces with d > nCells/100 : %.4f" % (dist > n_cells / 100).mean())
    print("  faces with d > nCells/10  : %.4f" % (dist > n_cells / 10).mean())

    far_face = dist > 65536
    far_cell = np.zeros(n_cells, dtype=bool)
    far_cell[owner[far_face]] = True
    far_cell[neighbour[far_face]] = True
    print("  cells with a neighbour > 65536 away : %.4f" % far_cell.mean())

    level_path = os.path.join(poly, "cellLevel")
    if os.path.exists(level_path):
        level = read_label_list(level_path)
        if len(level) == n_cells:
            print("  cells per level:", np.bincount(level).tolist())
            for lv in range(int(level.max()) + 1):
                m = (level[owner] == lv) & (level[neighbour] == lv)
                if m.sum():
                    print("  level %d: faces %d median %d p90 %d far(>nCells/100) %.4f"
                          % (lv, int(m.sum()), int(np.median(dist[m])),
                             int(np.percentile(dist[m], 90)),
                             float((dist[m] > n_cells / 100).mean())))


if __name__ == "__main__":
    main()
