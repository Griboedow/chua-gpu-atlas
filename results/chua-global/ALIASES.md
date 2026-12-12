# Which design records specify exactly the same orbit?

The [538 design records](../chua-design/index.json) contain **521 distinct parameter–orbit points** up to time translation, or **519** if centrally inverted partners are identified. All repeated parameter values are shared between the reference cards and the critical word data. Seventeen pairs select the same orbit. The other two pairs select its distinct inverse partner.

The numbers above count points at the printed settings. [Five additional pairs](../chua-join/README.md) are connected across different settings. The [complete comparison](README.md#what-did-the-comparison-prove) thus gives 514 global layers up to inversion among these 538 records.

| Card | Critical word record | Selected member |
|---|---|---|
| A01 | S08_CRLRRRRRRR | Same |
| A02 | S08_CRLRRRRR | Inverted |
| A03 | S08_CRLRRR | Same |
| A04 | S08_CRLRRRLRLR | Inverted |
| A05 | S08_CRLRRRLRLRLR | Same |
| A06 | S11_CRLRRR | Same |
| E03 | E05_CRL | Same |
| E04 | E05_CRLRR | Same |
| P55 | S08_CRLRRRRRRRR | Same |
| P65 | S08_CRLRRRRRRRRRR | Same |
| P75 | S08_CRLRRRRRRRRRRRR | Same |
| P85 | S08_CRLRRRRRRRRRRRRRR | Same |
| S03 | S08_CRLLR | Same |
| S04 | S08_CRL | Same |
| S05 | S08_CRLRR | Same |
| S06 | S08_CRLRRRR | Same |
| S07 | S08_CRLRRRRRR | Same |
| S09 | S11_CRL | Same |
| S10 | S11_CRLRR | Same |

## Proof

Use the classical lossless transect $\alpha=9$, $m_0=-8/7$, $m_1=-5/7$. Read every $\beta$ as an exact decimal rational. Grouping by rational equality yields 500 singleton groups and 19 groups of size two. Distinct groups have different parameters and hence different points in the space of parameter–orbit pairs, even allowing phase and inversion.

For each doubleton, reconstruct the card and the critical word. Before choosing a partner they supply identical shooting data, including every initial state, flight time, region, closure sign and decimal $\beta$. Thus the [fixed-parameter shooting check](../../research/chua_separation/words.py) receives the same input and working precision for both records. It certifies the same unique solution in its shooting box. This step matters because a close match of rounded section coordinates alone would give no such guarantee.

The [verifier](../../research/chua_global/aliases.py) checks the selected signs and section coordinates against the [card](../chua-robust/boxes.json) and [word](../chua-robust/more.json) data. It also checks the certified peak and return counts and symmetry flag. A sign difference here occurs only for a nonsymmetric primitive cycle. The validated section hits exclude coincidence with its inverse at any phase. Thus $538-17=521$ points occur among selected members, and $538-19=519$ after inversion. Whether the two members can be joined through other parameters is a separate question.

## Replay

From the repository root, create the roots file as in the [separation replay](../chua-separation/README.md#replay). Then run

```bash
python research/chua_global/aliases.py --roots /tmp/chua-roots.json > /tmp/chua-aliases.json
diff -u results/chua-global/aliases.json /tmp/chua-aliases.json
```

The [data](aliases.json) give the member relation as `sign` equal to $+1$ for direct equality and $-1$ for inversion. The flight count covers one shooting period, which is half the physical period for symmetric solutions. The SHA-256 digest identifies the common shooting input serialized as compact JSON with sorted keys. The verifier compares the data directly before computing that digest.
