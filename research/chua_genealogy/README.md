# Reproduce the voltage comparisons and family graph

The [results page](../../results/chua-genealogy/README.md) gives the rule, proof and scope. From the repository root, replay the finite comparisons with Python 3.10 or later.

~~~sh
python research/chua_genealogy/build.py --check
~~~

This checks the two tables against the archived marker parameters, knot certificates and family registry. It compares all 561 pairs in stages, rejects duplicate signatures and checks the graph byte for byte. It does not rerun the source proofs. Run without `--check` to regenerate the graph.

## Recompute the interval records

Use the [forecast instructions](../../results/chua-layer-forecast/README.md#start-with-integer-input-only) to build the search library, install dependencies and produce `/tmp/roots.json`. Then run these commands from the repository root.

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/chua_layer_atlas/atlas.py forecast /tmp/roots.json --direction 0.006 -0.00035 0.00027 >/tmp/shift.json
python research/chua_genealogy/ranks.py /tmp/roots.json >/tmp/base.jsonl
python research/chua_genealogy/ranks.py /tmp/shift.json >/tmp/shifted.jsonl
diff results/chua-genealogy/base.jsonl /tmp/base.jsonl
diff results/chua-genealogy/shifted.jsonl /tmp/shifted.jsonl
~~~

Keep assertions enabled. [ranks.py](ranks.py) reuses the [normalized interval root](../chua_layer_atlas/validate.py) and [landmark subdivision](../chua_layer_atlas/voltage_proof.py) on each affine flight. Switch endpoints are transverse. Interior roots of the first voltage derivative are isolated in time order with nonzero second derivative. For symmetric cycles, the second half follows by inversion. Sorting disjoint enclosures of absolute values over one half or the full asymmetric period gives a permutation starting at its minimum. The script compares the lag gaps directly against descending powers of ten using interval inequalities.

Each JSON line records the normalized beta enclosure, offsets, closure sign `inv`, number of maxima, cyclic absolute ranks and a strict lower bound `gap_gt` on all lag gaps. The signed example values differ from their enclosed extrema by less than $10^{-10}$. [build.py](build.py) checks that the rank-only calculation and the example give the same lag code.

## Graph format

- `cards` indexes the 34 base markers. `jones` stores the exponent span and term count. The switch word, voltage bands and signed ranks each use a minimum over rotations and whole-orbit inversion. Independent minima weaken an obstruction safely. For an asymmetric pair the two knots follow the order of the [source members](../../results/chua-layer-forecast/cards.json).
- `excluded` counts cumulative pair exclusions. `changed_absolute_order` lists the markers whose full absolute order differs at the shifted point.
- `events` gives directed numerical parent and child relationships. The suffixes SB and PD describe symmetry breaking and period doubling. The child groups inverted partners. Source estimates retain the individual closure errors and fallback flags from the [branch search](../chua_meshes/chua_branch_relations.py). Duplicate paths share an edge only for the same root and event prefix with agreeing beta estimates. Off-centre seeds use the registry's continuation back to the classical section. A fold candidate alone gives no parent.
- `sequences` lists ordered return groups with block count, peak count and beta. Additional IDs lie outside the 34-marker comparison. `links` associates exact decimal or rational parameters with pairs of coexisting cycles. A daughter node here stands for both partners, with separate certificate IDs in `orbits`.
