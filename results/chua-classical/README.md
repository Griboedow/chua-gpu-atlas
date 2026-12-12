# One β window for each of 251 Chua charts

Pick a record below and fix any admissible triple of circuit controls. That layer has **exactly one open β interval of strict attraction** on this scan. This includes the 230 asymmetric charts. Their inverted orbits have the same endpoints.

[Classical windows](windows.json) · [Full charts](full.json) · [Proof of the width formula](INTERVAL.md) · [Other symmetric charts](../chua-symmetric/README.md) · [Global classification](../chua-global/README.md)

## A narrow example

For `S08_CRLLLLLLLL` at $(\alpha,h_0,h_1)=(9,-9/7,18/7)$ the computed window starts at about $14.3011627256184894$ and ends at about $14.3011627256185198$. Its width is $3.04241638584\times10^{-14}$. Inside, one least period gives 25 voltage maxima and five upward crossings of $x=0$. Repeatedly sampling β with a step of $10^{-12}$ could easily miss this interval.

Each row of [windows.json](windows.json) gives interval enclosures of the endpoints and width. The width is computed **before** rounding the endpoints for display. The signs in `lower_sign` and `upper_sign` are transverse multipliers of the return defined by `closure`. For direct closure $+1$ they apply to the full period. For closure $-1$ they apply to a half period followed by inversion, so the corresponding full-period multipliers are their squares. The lower sign alone does not establish a stable doubled branch.

## When must β change?

[Compare the two scans](../chua-global/SCAN.md#how-much-must-i-retune). The second control setting moves every one of these 251 windows and the other 129 completely past its original interval. Any pair of viable β values for the same layer at the two settings must differ by more than 0.03913. See the [complete calculation](corner.json).

## How to change the controls

The certified ranges are $9\le\alpha\le9.015$, $-1.30\le h_0\le-1.27$ and $2.57\le h_1\le2.58$. Use the [replay](#replay) to generate the matched binary chart files. For instance, compare one asymmetric and one symmetric record at a corner.

~~~sh
python research/chua_classical/query.py /tmp/clproof --arcs /tmp/classline \
  --id E05_CRLL S11 --controls 9.015 -1.30 2.58 --decay
~~~

The query accepts finite decimals and fractions. Omitting `--controls` selects the exact classical settings. The optional [decay estimates](INTERVAL.md) describe attraction near each end. The query solves both neutral equations at the chosen controls by interval Newton and checks each solution against the chart's uniqueness bounds. A failed enclosure gives no numerical answer. These computations use the matching files from the same verified replay, including their original IDs. Both verifiers reject an exchange of the line and box formats.

## Why this gives the entire interval

A duration $T$ of one selected flight replaces β as a coordinate. This choice lets the orbit pass through a fold without losing its graph over $T$. The proof has three steps.

1. **Anchor the classical arc.** The [line verifier](../../research/chua_classical/line_windows.py) reconstructs each primitive attracting orbit at the exact decimal β of its design record. It checks all three starting coordinates up to a common sign. The [fixed-β proof](../../research/chua_word_prediction/enclose.py) compares outward switching hits with one another and with their inversions. In the direct case it therefore excludes both a shorter period and an inversion symmetry. The recorded `pivot` counts outward visits from the shooting start to the phase used in the duration chart. After this rotation, inclusion in the chart's uniqueness box proves identity. The same test independently places the two neutral solutions on this arc, one on each side of the marker.
2. **Follow the same graph over the full control box.** The [chart verifier](../../research/chua_classical/full.py) checks that the classical duration interval lies strictly inside the box chart's range at those controls. Both charts use the same duration, orientation, signs and closure. At one duration we prove identity by inclusion or by an additional validated solve. The identity extends across the common interval by continuity and local uniqueness. [Neighboring cells](../chua-join/BARRIERS.md#repeated-itineraries) and terminal faces join by the same reasoning. First-exit tests prove that every flight stays in its prescribed region and meets its endpoint transversely.
3. **Locate the strict band.** The [derivative proof](INTERVAL.md) gives exactly one crossing of each Schur margin on every fiber. Neither can leave the chart through its terminal faces. The crossings have fixed order since the margins cannot vanish together. Both margins are positive between the crossings and at least one is negative outside. The band between the crossings is connected, being homeomorphic in chart coordinates to the control box times an open interval. Its projection to β on each fiber is one-to-one. With $T_\pm$ the two neutral durations, the width is $\beta(T_+)-\beta(T_-)$. This result allows other layers to overlap the same β values.

**Period and symmetry.** Retain the time of traversal when mapping the chart into orbit space modulo time shift. This time is the sum of the durations for direct closure and twice the sum for inverted closure. On the strict band the multiplicity of the traversal is locally constant. Indeed, the least-period return and each finite iterate are contracting in the spectral sense at the orbit. Their periodic points continue uniquely by the implicit function theorem, and the continued least-period point also solves the iterated equation. The distinct outward hits of the least period remain distinct locally. This fixes the multiplicity. Likewise an inversion symmetry persists by local uniqueness of the periodic point up to phase, while lack of symmetry persists by disjointness from the inverted orbit. Thus the whole band retains the primitive period and symmetry of its marker. Inversion maps each asymmetric orbit to a different sink. It conjugates the flows at identical controls and β, giving the same stability interval for the partner. No assertion about connecting the two partners follows solely from this conjugacy.

**Why a continuation cannot escape.** The whole closed chart has compact image with the traversal time retained. Intersect with primitive strict sinks carrying their least periods. This is relatively closed. Each retained point lies strictly between the duration faces. A nearby sink has the same transverse hit sequence and closure, and the selected duration varies continuously. Hence it has nearby chart coordinates, including when a circuit control is on a wall of the allowed box. Local uniqueness of the matching solution puts it in the chart. The intersection is relatively open as well. Since its stable band is connected and contains the marker, it is the entire component through that marker. If inversion is quotiented out, apply this argument to the union with its reflected image.

## Counting maxima and returns

On the classical arcs the [flight verifier](../../research/chua_layer_atlas/flight_bounds.py) isolates every velocity zero with a monotonicity check and interval Newton. It tests the voltage at each extremum, excluding both unintended switches and a tangency to $x=0$. Between extrema the voltage is strictly monotone. Half the number of simple turns per period counts maxima, and half the number of transverse zeros counts upward returns. For inverted closure include the reflected half first. The same check on classical slices of the [nine earlier](../chua-join/WIDTHS.md) and [120 repeated](../chua-symmetric/INTERVAL.md) charts supplies [129 further counts](counts.json).

## Replay

From the repository root follow the [common setup](../chua-separation/README.md#replay) through generation of `/tmp/chua-roots.json`. Use fresh directories, one thread per BLAS process and enabled Python and C++ assertions. The [numerical seeds](../../research/chua_classical/chart_seeds.py) only choose trial values. The line and box runs each require both the polynomial proof and the independent physical checks.

~~~sh
export OPENBLAS_NUM_THREADS=1
python research/chua_classical/chart_seeds.py /tmp/classseeds --roots /tmp/chua-roots.json --jobs 4
g++ -DCHUA_CLASSICAL_LINE -std=c++17 -O3 -ffp-contract=off research/chua_symmetric/boxes.cpp -o /tmp/bxl
python research/chua_symmetric/boxes.py /tmp/bxl /tmp/classseeds /tmp/classline --jobs 4 --widths /tmp/classwidths.json
diff results/chua-classical/line-widths.json /tmp/classwidths.json
python research/chua_classical/line_windows.py /tmp/classline --roots /tmp/chua-roots.json --jobs 4 > /tmp/line.json
diff results/chua-classical/windows.json /tmp/line.json

python research/chua_classical/chart_seeds.py /tmp/clfull --full --roots /tmp/chua-roots.json --jobs 4
g++ -std=c++17 -O3 -ffp-contract=off research/chua_symmetric/boxes.cpp -o /tmp/bxr
python research/chua_symmetric/boxes.py /tmp/bxr /tmp/clfull /tmp/clproof --jobs 4 --widths /tmp/full-widths.json
diff results/chua-classical/full-widths.json /tmp/full-widths.json
python research/chua_classical/full.py /tmp/clproof --arcs /tmp/classline --jobs 4 > /tmp/full.json
diff results/chua-classical/full.json /tmp/full.json
~~~

To check one record, add the same `--id E05_CRLL` to each Python command, including both calls to `boxes.py`, and compare that single row. The [mesh and arithmetic](../chua-symmetric/INTERVAL.md) may change with the numerical environment. All inclusions, identifications and physical checks must pass. To reproduce the additional classical counts, first replay the [120 charts](../chua-symmetric/README.md#replay-the-repeated-itineraries) to obtain `/tmp/symfinal` and verify the [nine charts](../chua-join/BARRIERS.md#replay). Then run

~~~sh
python research/chua_classical/counts.py /tmp/symfinal --roots /tmp/chua-roots.json --jobs 4 > /tmp/counts.json
diff results/chua-classical/counts.json /tmp/counts.json
~~~

## Why the counts hold throughout the control box

[Full-box counts](global-counts.json) · [Verifier](../../research/chua_classical/global_counts.py)

Once the classical counts are known, one can prove their persistence by ruling out **double roots**. A maximum can appear or disappear only at a multiple zero of the voltage derivative or at a switching hit. A pair of crossings of $x=0$ can appear or disappear only at a multiple zero of $x$ in a middle flight. At switching hits $x=\pm1$ and the derivative is nonzero by the preceding physical checks. Connectedness of the chart then gives the same counts everywhere. The known primitive period on its strict part ensures that these counts refer to a single traversal.

Here is a short test that does not require locating every maximum again. Write $f=\dot x$ for any flight or $f=x$ for a middle flight. For a flight lasting $t$, use elapsed time $u\in[0,t]$, origin $p=0$ on an exterior flight and $p=t$ on a middle flight. With $r$ the real eigenvalue and $s\pm iw$ the other two, $w>0$, write

$$
f(u)=R e^{r(u-p)}+e^{s(u-jt)}(A\cos\theta+B\sin\theta),
\qquad\theta=w(u-jt),\quad j\in\{0,1\}.
$$

The [same endpoint formulas](../../research/chua_join/tube.py) used for first exits supply the coefficients. Either endpoint $j$ suffices for the sinusoid. Set $Z=R e^{r(u-p)-s(u-jt)}$. If $f=f'=0$ then

$$
A\cos\theta+B\sin\theta=-Z,\qquad
w(B\cos\theta-A\sin\theta)=-(r-s)Z.
$$

Squaring and adding after division of the second equation by $w$ leaves only one possible elapsed time,

$$
C=|Z|=w\sqrt{\frac{A^2+B^2}{(r-s)^2+w^2}},\qquad
u=p+\frac{\log(C/|R|)+s(p-jt)}{r-s}.
$$

The verifier bounds $R$ and $r-s$ away from zero and uses an endpoint representation with $C>0$. It proves either $u\notin[0,t]$ or incompatibility with one of the two equations. Another equivalent rejection test uses the argument of $(A+iB)e^{-i\theta}=-Z(1+i(r-s)/w)$. The difference of the arguments must be a multiple of $2\pi$, so the sine of half the difference must vanish. All checks use interval bounds on whole parameter cells, bisecting cells when necessary. The reported `checks` counts successful double-root exclusions, with two tests per middle flight and one per exterior flight in each accepted subcell.

After the preceding replays, verify the global counts on all 380 charts with

~~~sh
python research/chua_classical/global_counts.py /tmp/clproof --repeated /tmp/symfinal --roots /tmp/chua-roots.json --jobs 4 > /tmp/global-counts.json
diff results/chua-classical/global-counts.json /tmp/global-counts.json
~~~
