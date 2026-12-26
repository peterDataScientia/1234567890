"""Reproduce distances from changed receptor atoms to the original docking box."""
import csv
import json
import math
from pathlib import Path

root = Path(__file__).resolve().parent
with (root / 'receptor_manifest.csv').open() as f:
    manifest = list(csv.DictReader(f))
grids = {r['pdb']: ([float(r['center_'+k]) for k in 'xyz'],
                     [float(r['size_'+k])/2 for k in 'xyz'])
         for r in manifest if r['variant'] == 'primary'}
for r in manifest:
    assert grids[r['pdb']] == ([float(r['center_'+k]) for k in 'xyz'],
                               [float(r['size_'+k])/2 for k in 'xyz'])
groups = {}
with (root / 'atom_differences.csv').open() as f:
    for r in csv.DictReader(f):
        pdb = r['pdb']
        residue = ':'.join(r['atom'].split('|')[:3])
        center, half = grids[pdb]
        g = groups.setdefault((pdb, residue), dict(pdb=pdb, residue=residue,
            min_center_A=math.inf, min_box_A=math.inf, atoms_inside_count=0))
        for key in ('primary', 'alternate'):
            a = json.loads(r[key])
            if a is None:
                continue
            d = [abs(x-y) for x,y in zip(a[0],center)]
            g['min_center_A'] = min(g['min_center_A'],math.hypot(*d))
            g['min_box_A'] = min(g['min_box_A'],math.hypot(*(max(x-y,0) for x,y in zip(d,half))))
            g['atoms_inside_count'] += int(all(x<=y for x,y in zip(d,half)))
# Counts are atom-variant records, not unique atoms. Distance to the box does
# not establish minimum distance to the actual docked ligand or scoring cutoff.
with (root / 'changed_atoms_grid_distance.csv').open('w',newline='') as f:
    w = csv.DictWriter(f,fieldnames=list(next(iter(groups.values()))))
    w.writeheader()
    for g in groups.values():
        g['min_center_A'] = f"{g['min_center_A']:.6f}"
        g['min_box_A'] = f"{g['min_box_A']:.6f}"
        w.writerow(g)
