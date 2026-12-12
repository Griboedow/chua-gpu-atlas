# Chua’s circuit FAQ

How do you get a double scroll, find a periodic orbit or tell which knot it forms? Start with a simulation, then use the atlas to check what the picture suggests.

[Run the simulator](chua-simulator.md) · [Browse 34 orbits](chua-layer-cards.md#choose-a-family) · [Predict a layer](chua-layer-forecast.md)

| Choose a topic | Questions |
|---|---|
| [Circuit parameters](#circuit-parameters) | Equations, diode slopes, units and component values |
| [Running a simulation](#running-a-simulation) | Double scroll, zero start, chaos and coexisting attractors |
| [Periodic orbits and layers](#periodic-orbits-and-layers) | Period, peaks, returns, symmetry, stability and window width |
| [Knots and links](#knots-and-links) | Comparing shapes and reconstructing a curve from voltage |
| [Growth and limits](#growth-and-limits) | Exponential counts, tuning, coexistence and open questions |
| [Predictions and evidence](#predictions-and-evidence) | Choosing a branch, checking a forecast and understanding its limits |

## Circuit parameters

### What is Chua’s circuit?

Chua’s circuit couples two capacitors, an inductor, a resistor and a nonlinear element called Chua’s diode. It can produce steady voltages, repeating oscillations or chaotic motion. In the atlas, $x$ and $y$ are scaled capacitor voltages and $z$ is a scaled inductor current. One point $(x,y,z)$ specifies the state. Its path through three dimensions is the phase portrait.

### Which equations does the simulator use?

$$
\dot x=\alpha[y-x-h(x)],\qquad
\dot y=x-y+z,\qquad
\dot z=-\beta y-\gamma z.
$$

The diode law is $h(x)=m_1x+(m_0-m_1)\operatorname{clip}(x,-1,1)$. Clipping limits the last factor to the interval $[-1,1]$. The current is continuous as the slope changes at $x=\pm1$.

### What do α, β, γ, m₀ and m₁ mean?

| Parameter | Meaning | Classical example |
|---|---|---|
| $\alpha=C_2/C_1$ | Capacitance ratio | $9$ |
| $\beta=R^2 C_2/L$ | Sets how strongly the second voltage drives the current | $100/7$ |
| $\gamma=R R_L C_2/L$ | Damping from the coil resistance $R_L$ | $0$ |
| $m_0$ | Diode slope inside the breakpoints | $-8/7$ |
| $m_1$ | Diode slope outside the breakpoints | $-5/7$ |

Here $R$ couples the capacitors and $L$ is the inductance. Both slopes are dimensionless. A paper that defines its nonlinear function as $x+h(x)$ quotes slopes **one larger** than these. [Parameter conventions](methods.md#equations-and-parameter-conventions)

### How do I convert an orbit to volts and seconds?

Multiply $x$ and $y$ by the first diode breakpoint voltage $B$ and the period by $R C_2$. In the [precharge experiment](chua-precharge.md#component-map-and-the-second-diode-breakpoint), the current convention gives $I_L=-Bz/R$. That hardware model includes another pair of breakpoints at large voltages. Check the [period and tolerance comparison](chua-saddle-period.md) before applying a prediction to a device.

## Running a simulation

### How do I get a double scroll?

Use the classical values above and start at $(0.7,0,0)$. Try discarding 200 time units and plotting the next 80 in the [simulator](chua-simulator.md). Look for turns around one lobe followed by a switch to the other. To search nearby, hold the other four parameters fixed and vary $\beta$ between 14 and 14.7. A coarse sweep can miss narrow periodic windows.

### Why does a zero start give a flat line?

The origin is an equilibrium. All three derivatives vanish there, even when a small perturbation would grow. Try a nonzero start. At the classical settings there are also equilibria at $(1.5,0,-1.5)$ and its negative.

### How do I find all equilibria for my settings?

For $\alpha,\beta>0$ and $\gamma\ge0$, set all three derivatives to zero. Intersect the diode graph with the line $h(x)=-\beta x/(\beta+\gamma)$. Each intersection gives $y=\gamma x/(\beta+\gamma)$ and $z=y-x$. If a line segment coincides with the diode graph, every point along it yields an equilibrium.

### Does a double scroll prove chaos?

No. Periodic orbits can also visit both lobes. Compare a longer trace, several starting states and a finer integration. A positive finite-time Lyapunov exponent measures growth of small perturbations over the observed interval. A transient can produce this signal too. [Survey tests and limitations](methods.md#numerical-method-and-interpretation)

### Can the same circuit produce three different oscillations?

Yes. Set $\alpha=8.41$, $\beta=12.23$, $\gamma=0.0435$, $m_0=-1.366$ and $m_1=-0.12$. Change only the initial state.

| Start $(x,y,z)$ | Attracting cycle | Approximate period |
|---|---|---:|
| $(0.55,-0.36,0)$ | Right lobe | 2.08431 |
| $(-0.55,0.36,0)$ | Left lobe | 2.08431 |
| $(-10.65,-10.05,0)$ | Both lobes | 1.94374 |

Each attractor has its own **basin**, the set of starts that approach it. All three are **hidden**. Their basins avoid a neighborhood of every equilibrium. [Proof and initial voltage ranges](chua-explicit-hidden.md)

### Can I rule out oscillations without simulating?

For example, at $\alpha=9$ and $\gamma=0$, every bounded trajectory approaches the equilibrium set if $\beta>25$, for every locally Lipschitz memoryless diode law. Below that threshold the answer can depend on the diode. [General criterion including coil loss](chua-global-relaxation.md)

## Periodic orbits and layers

### How do I measure the period?

Find the shortest time $T>0$ after which the entire nonconstant state repeats. Look for repeated crossings of a plane in the same direction with the same two remaining coordinates. Check several repetitions. Nearly matching values suggest a period. The [orbit solver](../results/chua-layer-forecast/README.md#start-with-one-orbit) checks closure using the equations between diode switches.

### Can I choose a knot and ask for the settings?

For $T(p,\pm(2p-1))$ or $T(p,\pm(2p+1))$, $p\ge2$, use the [torus knot calculator](../results/chua-torus/README.md). It gives $10p$ or $10p+5$ voltage maxima respectively. Select the mirror by negating all three initial coordinates. For a [175-peak example](../results/chua-torus-windows/README.md#initial-states), enter every decimal digit and keep the parameter and initial-state tolerances separate.

[Search by knot and tolerance](../results/chua-design/README.md). For example, A04 keeps its 25 peaks and T(2,5) knot when each of four parameters changes by at most 2.18 × 10⁻⁸. This [local guarantee](../results/chua-robust/README.md) leaves the basin of attraction unspecified.

### What is the smallest possible peak count?

Three in the entire [four-parameter box](../results/chua-stopping/README.md). A periodic sink needs at least three outward passages through the outer equilibrium levels and at least four actual diode switches. At the other extreme, [two 75-peak cycles](../results/chua-contrast/README.md) have widths differing by nearly 50 orders of magnitude.

### Why can one period contain several peaks and returns?

The cards count local maxima of $x$ and upward crossings of $x=0$ separately. [P85](chua-layer-cards.md#p85) has **85 peaks and 17 upward crossings** in one full period. A solver may instead use outward crossings of $x=1$ or $x=-1$ to locate a particular orbit.

### Why do some orbits have a mirror partner?

The equations are unchanged under inversion of the entire motion. On a symmetric orbit the inverted state occurs half a period later, so the mean voltage is zero. Otherwise inversion gives a distinct orbit. [What happens at symmetry breaking](chua-symmetry-dc.md)

### What does the stability number ρ tell me?

The two transverse Floquet multipliers describe how nearby displacements change over one full period. The larger of their absolute values is $\rho$. If $\rho<1$ the cycle attracts locally. If $\rho>1$ it is unstable. Equality needs further analysis. The cards use a [specific choice of reference orbit](chua-layer-cards.md#reading-a-card) in each window.

### What is the difference between a window, a layer and a sheet?

In the lossless atlas you can vary [α, β, m₀ and m₁](#circuit-parameters) while γ stays zero. A **layer** consists of the settings and periodic orbits you can reach by following one orbit continuously while it stays attracting. Two different layers can share the same circuit settings.

![The point marked A04 on the middle sheet gives the repeating voltage curve on the right.](assets/chua-layer.svg)

A **sheet** joins selected settings from a layer. Here m₁ = −5/7. Each dot gives one value of β for a pair (α, m₀). The orange dot marks [A04](chua-layer-cards.md#a04) at α = 9, m₀ = −8/7 and β ≈ 14.3076886074.

Hold α, m₀ and m₁ fixed and vary β alone. A **window** is an interval over which the orbit stays attracting. One layer can give [several windows](../results/chua-global-width/README.md). To measure a window’s width, [follow the same orbit in both directions in β](../research/chua_layer_atlas/WINDOWS.md) to its stability boundaries. For [A04](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?layer=A04&beta=14.3076886074#windows) the endpoints are approximately 14.30768316 and 14.30769565. Their difference gives the width in β. The thickness of the drawing has no numerical meaning.

### How do I tell whether two cycles are on the same layer?

Count outward crossings of the levels $x=\pm(1-h_0/h_1)$ in the [atlas box](../results/chua-global/README.md). Different counts or different cyclic order rule out a connection through strictly attracting cycles. The [linking word can be read directly from one voltage trace](../results/chua-infinite-components/WORD.md) over a full least period. Matching counts and order leave more to check. The [partner crossing test](../results/chua-partner/README.md) and [isolating charts](../results/chua-symmetric/README.md) settle every remaining pair in the published sample, together with the identity and path certificates. [Compare two orbit IDs](../results/chua-global/README.md) or inspect a [certified connecting path](../results/chua-global-width/README.md).

### Can I enter β and find all the cycles in the sample?

For the [two infinite torus series](../results/chua-torus/README.md), **Check β** uses all available digits. These windows are [pairwise disjoint](../results/chua-torus-windows/README.md#which-window-contains-a-given-parameter). A hit specifies a unique return count and two mirror orbits. A candidate still requires verification.

Use the [exact β lookup](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html#scan) with $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$, $\gamma=0$. It distinguishes confirmed matches from uncertain comparisons near endpoints. Try `14.31101908580433116096602669590494`. At least [four stable cycles](../results/chua-quartet/README.md) coexist. The [517 windows](../results/chua-global/SCAN.md) are a finite sample. An empty answer leaves other cycles possible.

### How precise must my control be?

For a chosen window, `short_beta` uses the fewest fractional decimal places that work. For maximum tolerance to β drift, use `center_beta` with its verified `center_radius`. The state listed in the design record is a solver seed at the original marker. For changes to several settings use a joint tolerance or [recompute the window](../results/chua-classical/README.md). Rounding all parameters independently can move an entire window past the new β.

### Will a fixed β work when the other controls vary?

It works on a control set with continuous single windows exactly when the largest lower endpoint stays below the smallest upper endpoint, provided the set is compact and nonempty. The difference is the [common width](../results/chua-global/SCAN.md#how-much-must-i-retune). For every one of the 380 layers with a full parameter chart, two allowed settings already force a retuning of more than 0.03913 in β. [Select S08](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global-width/README.html?layer=S08#windows) and open the second setting to see the shift.

### Is the width determined by peak count?

No. Choose a parameter scan and a branch. Measure its interval of attraction, or take the union of the intervals if any cycle of the family will do. In the [E09 example](../results/chua-global-width/README.md) these differ even with the scan fixed. For one sequence near a homoclinic tangency [the width scales quadratically](../results/chua-infinite-components/SCALING.md) with distance to the tangency. [Choose a peak count](../results/chua-finite-width/README.md#select-a-peak-count-and-compare-widths) to predict one or two such windows.

## Knots and links

### Do more complicated knots require finer tuning?

In the [two torus series](../results/chua-torus-width/README.md) the leading term for the number of decimal places needed to round a window center safely is about $0.9474\sqrt g$, where $g$ is the Seifert genus. Each index past 26 already [excludes ordinary double precision](../results/chua-torus-windows/README.md#which-windows-can-a-double-reach) for the control. Other families can have very different widths at the same genus.

### Can one fixed circuit have infinitely many attracting knots?

[Yes](../results/chua-torus-coexistence/README.md). The knots can have pairwise distinct genera and nonzero linking numbers. The proof gives a set of settings of Hausdorff dimension at least $1/2$ on the classical line, without identifying a specific decimal in that set. These are cycles making multiple excursions near a saddle. The [individual launch examples](../results/chua-torus/README.md) use one excursion and different settings for different indices.

### Do 25 peaks identify a particular knot?

Compare [A01](chua-layer-cards.md#a01) and [A04](chua-layer-cards.md#a04). Both have 25 peaks and five upward returns. A01 is an unknot, deformable into a circle without self-intersection. A04 is a $(2,5)$ torus knot. The knot belongs to the closed curve in state space.

### Can I predict the next knot from the parent orbit?

At a period doubling, use the [turn of the transverse direction](../results/chua-doubled/README.md#predicting-the-child-knot-from-the-parent). For instance S08_CR gives a doubled unknot. The following doubling gives a trefoil. In a symmetry-breaking transition with a primitive parent of the same limiting period the two children retain the parent's knot.

### How can I identify a knot from my orbit?

First verify a full cycle. The [polygon calculation](../research/chua_layer_atlas/ISOTOPY.md) checks that the exact curve can be deformed into a polygon without crossings in space. Its planar diagram records which strand passes over the other. The diagram specifies the knot even when software cannot supply a short name.

### When do two records have the same knot?

In the [541-record comparison](../results/chua-peak-knots/README.md), compare two integers. Take the odd part of $|\Delta(2)|$ for the Alexander polynomial and the coefficient of $h^3$ in the Jones polynomial $V(e^h)$. Matching both is necessary and sufficient on this sample, including the inverted partners. The second number changes sign under inversion. For arbitrary knots these invariants can coincide. Even within the atlas [K13 and K15](https://griboedow.github.io/research/chua-gpu-atlas/results/chua-global/README.html?a=K13&b=K15#global) have the same knot on different layers.

### Can one voltage channel be enough?

Yes. A genuine switch in an ideal calibrated record [determines all five circuit parameters](../results/chua-signal/README.md) under the stated assumptions. Use the CSV tool to test a sampled record. To compare periodic records, [two comparisons per extremum](../results/chua-genealogy/README.md) distinguish the 34 illustrated markers up to inversion. [A published laboratory example](../results/chua-lab/README.md) shows why the calibration matters.

For a periodic signal with the correct period and known parameters, use either approach below. [Reconstruct the other two coordinates](chua-voltage-reconstruction.md) or use [voltage extrema and crossing speeds](../research/chua_layer_atlas/VOLTAGE.md) under the stated separation tests. Closely spaced strands make measurement error important.

### Can two attracting orbits be linked?

Yes. At one shared circuit setting the [S02 and S08 cycles](chua-link-certificate.md) cannot be separated by a sphere, even though their linking number is zero.

## Growth and limits

### If I know the number and order of all outward crossings, can I predict the knot?

No. In one family of words, the [number of possible attracting knots grows exponentially](../results/chua-growth/EXPONENTIAL.md) with the word length. Even adding the number of peaks, the number of switches and the winding around the same type of companion knot leaves this ambiguity. The full voltage trace contains more information.

### Can arbitrarily fine tuning still reveal different knots?

Yes. Near a particular tangency there is a [set of dimension one](../results/chua-growth/LIMITS.md) around each point of which every interval contains exponentially many choices as the crossing budget increases. This says nothing about the proportion of settings you will hit by sampling uniformly.

### Can I leave the knobs alone and get infinitely many attracting knots?

[Yes, mathematically](../results/chua-computable/README.md). A nested construction specifies one such computable number. At that setting different initial conditions select different attracting cycles. Truncating the number can lose cycles. For a finite experiment see [four coexisting cycles](../results/chua-quartet/README.md).

### Can every knot occur?

This is open for the box as a whole. [Peak counts restrict braid index, genus and crossing number](../results/chua-knot-range/README.md), and central symmetry rules out some knots entirely on that branch. Arbitrarily high complexity does not settle universality.

### When does a search know it is finished?

At a [positive attraction margin](../results/chua-effective/README.md), a finite cover reaches every qualifying global layer. Counting distinct components is a further step. With no margin, [the number at each fixed outward count is finite](../results/chua-growth/UPPER.md), but [an unconditional stopping rule](../results/chua-stopping/DECISION.md) for all counts is still missing.


## Predictions and evidence

### What must I supply to predict a layer?

Choose a circuit and an orbit branch. A small region around a crossing into $x>1$ or $x<-1$ can distinguish the desired solution. Even **identical parameters, peak counts and switching sequences** can give [two different periods](chua-layer-forecast.md#choosing-a-branch). The [prediction rule](chua-layer-forecast.md#the-rule) follows a selected branch locally as the circuit changes.

### Why can a forecast stop while the orbit still attracts?

One way to choose a point in a window is to keep a return multiplier fixed and solve for $\beta$. In [one verified example](../research/chua_layer_atlas/BRANCH.md) that curve turns at **43.725085%** of the requested change. The orbit still attracts, but following that same choice continuously would require reversing the change.

### How accurate is a prediction?

Check the error bound for that individual test. The [high-precision comparison](../results/chua-layer-forecast/README.md#high-precision-forecasts) records the prediction before checking the destination with interval arithmetic. Its bounds apply to the full saved numbers at the tested endpoints. Intermediate slider positions, browser simulations and physical devices have different error sources.

### Does the atlas cover every orbit?

The [34 cards](chua-layer-cards.md) illustrate a general method. The classical parameter line has [infinitely many attracting windows](chua-infinity-certificate.md). For a [specified parameter box](chua-orbit-bounds.md), a refining search eventually covers each attracting cycle satisfying the [regularity conditions](chua-layer-forecast.md#coverage-theorem-and-its-limits). There is no known last search level. The [global classification](../results/chua-global/CLASSIFICATION.md) gives a finite graph per outward crossing count. There are [countably infinitely many layers](../results/chua-infinite-components/README.md) over all counts. A practical decision procedure for every pair remains open.

[Atlas overview](../README.md) · [Research reports](README.md) · [Definitions](terminology.md) · [Code](../research/README.md) · [Data](../results/README.md)
