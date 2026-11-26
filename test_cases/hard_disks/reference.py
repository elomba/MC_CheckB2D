"""Independent hard-disk Metropolis simulation and Henderson references."""
import json
import math
import random
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

CASE = Path(__file__).resolve().parent
EDGES = 1 + np.arange(11)*0.0025
ANNULI = np.pi*np.diff(EDGES**2)


def henderson(eta):
    return (1 + eta*eta/8)/(1-eta)**2


def contact_from_counts(counts, area, n):
    midpoints = (EDGES[1:] + EDGES[:-1])*0.5
    rdf = counts*area/(n*(n-1)/2*ANNULI)
    return float(np.exp(np.polyfit(midpoints-1, np.log(rdf), 1)[1]))


def independent(eta):
    """Reference at N=256. Cell width >= sigma and symmetric single-disk proposals."""
    nside = 16
    n = nside*nside
    area = n*math.pi/(4*eta)
    length = math.sqrt(area)
    nc = int(length)
    width = length/nc
    pos = [((x+0.5)*length/nside, (y+0.5)*length/nside)
           for x in range(nside) for y in range(nside)]
    cell = [set() for _ in range(nc*nc)]

    def cell_id(x, y):
        return int(x/width) + nc*int(y/width)

    neighbors = [[(x+dx) % nc + nc*((y+dy) % nc) for dx in (-1, 0, 1) for dy in (-1, 0, 1)]
                 for y in range(nc) for x in range(nc)]
    cell_ids = [cell_id(*p) for p in pos]
    for i, c in enumerate(cell_ids):
        cell[c].add(i)

    rng = random.Random(352077+int(100*eta))
    displ = 0.45 if eta < 0.4 else 0.23
    accepted = 0
    blocks = []
    counts = np.zeros(10)
    frames = []
    for sweep in range(24000):
        for _ in range(n):
            i = rng.randrange(n)
            x, y = pos[i]
            new_x = (x + rng.uniform(-displ, displ)) % length
            new_y = (y + rng.uniform(-displ, displ)) % length
            dest = cell_id(new_x, new_y)
            overlap = False
            for c in neighbors[dest]:
                for j in cell[c]:
                    if j != i:
                        dx = abs(new_x-pos[j][0])
                        dy = abs(new_y-pos[j][1])
                        dx, dy = min(dx, length-dx), min(dy, length-dy)
                        if dx*dx + dy*dy < 1.0:
                            overlap = True
                            break
                if overlap:
                    break
            if not overlap:
                pos[i] = new_x, new_y
                if dest != cell_ids[i]:
                    cell[cell_ids[i]].remove(i)
                    cell[dest].add(i)
                    cell_ids[i] = dest
                accepted += 1
        if sweep >= 4000 and (sweep+1) % 10 == 0:
            frames.append(np.asarray(pos, dtype=np.float32)/length)
            tree = cKDTree(pos, boxsize=length)
            counts += np.diff(tree.count_neighbors(tree, EDGES))/2
            if (sweep+1) % 1000 == 0:
                blocks.append(contact_from_counts(counts/100, area, n))
                counts[:] = 0
    work = CASE / "work" / f"host_{eta}"
    work.mkdir(parents=True, exist_ok=True)
    np.asarray(frames, dtype="<f4").tofile(work / "hs_frames.bin")
    g = float(np.mean(blocks))
    g_se = float(np.std(blocks, ddof=1)/np.sqrt(len(blocks)))
    return {"N": n, "sweeps": 24000, "acceptance": accepted/(24000*n),
            "g_contact": [g, g_se], "Z": [1+2*eta*g, 2*eta*g_se]}


if __name__ == "__main__":
    packing = (0.1, 0.3, 0.5)
    data = {str(eta): {"rho": 4*eta/math.pi, "Henderson Z": henderson(eta),
                       "beta P": (4*eta/math.pi)*henderson(eta)} for eta in packing}
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context("fork")) as pool:
        for eta, result in zip(packing, pool.map(independent, packing)):
            data[str(eta)]["independent MC"] = result
    (CASE / "reference.json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data, indent=2))
