# Attracting cycles by number of voltage peaks

[peaks.jsonl](peaks.jsonl) gives one verified parameter for every integer **K from 3 to 110**, plus **127, 129, 131, 137, 151, 173 and 201**. Here K counts local maxima of x in the least full period. The 115 records use distinct values of β. All have α = 9, m₀ = −8/7, m₁ = −5/7 and γ = 0.

The result gives an existence witness for each listed K. A specified K can admit several windows. A separate [interval exclusion](../chua-census/README.md) proves that no stable one- or two-peak cycle occurs at 14 ≤ β ≤ 14.7 on this slice. Combined with the witnesses, the attainable counts through 110 on this segment are exactly 3 through 110. [Check window widths](../chua-width/README.md) or [search the combined index](../chua-design/README.md).

All 115 witnesses have [certified knot diagrams](../chua-peak-knots/README.md). Together they give 108 knot types even after identifying mirror images. Their [stability intervals](../chua-global/SCAN.md) include 94 with no binary64 value of β inside.

## Verify the archived parameters

Run from the repository root with Python 3.12 and python-flint 0.9.0. Keep assertions enabled. Replay needs no compiled search library.

```bash
python research/chua_peak_search/verify.py results/chua-peak-search/peaks.jsonl 17 97 201
python research/chua_peak_search/verify.py results/chua-peak-search/peaks.jsonl --jobs 4 > checked.jsonl
```

Each output line gives the Krawczyk bound, a period enclosure, signed transverse trace and determinant, extrema counts and flight checks. The [verifier](../../research/chua_peak_search/verify.py) reconstructs approximate crossings from a single starting point and rounded flight times. The [interval calculation](../../research/chua_word_prediction/enclose.py) then verifies the orbit for the supplied decimal β with radius 10⁻¹⁵⁵. It checks every flight between consecutive switches, the least period, the full peak count and strict transverse attraction. It uses 190 decimal digits and state boxes of radius 10⁻⁹².

Keep β as a decimal string. Conversion to a double can move the value outside a narrow window.

| Field | Meaning |
|---|---|
| K, beta | Requested peak count and the fixed parameter to check |
| inv | −1 closes a half orbit by central inversion. +1 closes a full orbit directly. |
| sides | Sign of x at each outward crossing of the diode threshold |
| yz | Other two initial coordinates at the first outward crossing |
| dt | Integer flight times in units of 0.0001, alternating outer and central flights. These are starting guesses. |
| seed | Initial β and y on the inward section x = 1 for the coarse trajectory |
| attempts | Number of numerical corrections tried for this K up to the accepted candidate |

## Search independently

The [solver](../../research/chua_peak_search/search.py) needs NumPy, SciPy and a C++17 compiler in addition to python-flint. Tested with NumPy 2.3.5 and SciPy 1.17.0 on Linux. Use Bash for the range expansion.

```bash
cd research/chua_peak_search
g++ -std=c++17 -O3 -shared -fPIC count.cpp -o count.so
export OPENBLAS_NUM_THREADS=1
python search.py 17 19 --steps 20 --out quick.jsonl
python search.py {3..110} 127 129 131 137 151 173 201 --out rerun.jsonl
```

The only orbit descriptors supplied to the search are peak counts. The default grid has 101 values of β in [14.1, 14.55] and 301 values of y in [−0.414, −0.145]. The starting z puts the inward crossing on the unstable plane of the right outer equilibrium. The grid generates trial trajectories for every requested K at once. A fourth-order Runge–Kutta pass with step 0.03 stops after at most 110 outer visits. For a direct return the target is 2K extrema. A half return with inversion requires K extrema. Candidate starts are ranked by the return mismatch with weights 1 and 0.25 on y and z.

Multiple shooting corrects the trajectory and β together, targeting a transverse multiplier of +1/2 for the reflected half return or −1/2 for the direct return. A higher precision Newton step eliminates flight time changes and propagates the remaining corrections to a three-variable closing system. The subsequent fixed-parameter verification uses the Schur inequalities independently of these target multipliers.

The archived searches used the same grid and up to 40 attempts per K, split across batches. They required 217 corrections in total, at most 30 for any recorded K. Changes to compilers or numerical libraries can change candidate ordering. A different valid witness may result. A failed correction, early cutoff or failed interval check leaves the requested count unresolved.
