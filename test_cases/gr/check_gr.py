"""Independent near-contact radial histogram from the MC trajectories."""
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hard_disks.reference import EDGES, contact_from_counts
from io_checks import dump_frames


def contact_blocks(path):
    counts = []
    for _, bounds, coords in dump_frames(path):
        lengths = np.diff(bounds[:2], axis=1).ravel()
        xy = (coords[:, :2] - bounds[:2, 0]) % lengths
        tree = cKDTree(xy, boxsize=lengths)
        counts.append(np.diff(tree.count_neighbors(tree, EDGES))/2)
    assert len(counts) >= 20
    return np.array([contact_from_counts(np.mean(block, axis=0), np.prod(lengths), len(coords))
                     for block in np.array_split(counts, 20)])


def replay_contacts(path, lengths, natoms):
    frames = np.fromfile(path, dtype="<f4").astype(float).reshape(-1, natoms, 2)
    counts = []
    for frame in frames:
        tree = cKDTree((frame*lengths) % lengths, boxsize=lengths)
        counts.append(np.diff(tree.count_neighbors(tree, EDGES))/2)
    return np.array([contact_from_counts(np.mean(block, axis=0), np.prod(lengths), natoms)
                     for block in np.array_split(counts, 20)])
