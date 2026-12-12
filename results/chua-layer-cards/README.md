# Combined layer cards

To calculate an orbit, start with the [layer forecast](../../docs/chua-layer-forecast.md). The [reproduction guide](../chua-layer-forecast/README.md) compares the 34 illustrated examples with independently reconstructed orbits and tests predictions after a parameter change. This page explains how to reproduce the illustrations.

The [lossless WebP animation](../../docs/assets/chua-layer-cards.webp) and [34 static cards](../../docs/chua-layer-cards.md) associate the published parameter samples with reference motions and numerical knot types. The [video page](../../docs/chua-layer-cards.md#video) provides pause and seeking in an embedded GitHub player. This is a presentation of existing results, with no new orbit or mesh calculation.

## The introductory figure

The [illustration](../../docs/assets/chua-layer.svg) uses 12 [mesh samples](../chua-layer-atlas/readme-layer-view/README.md) per sheet. From top to bottom these are S09, A04 and S01. Each sheet joins selected representatives in $(\alpha,m_0,\beta)$ at $m_1=-5/7$, $\gamma=0$. The lines interpolate between samples. The gaps between sheets do not measure stability widths.

The marked node has $\alpha=9$, $m_0=-8/7$ and $\beta\approx14.3076886074$. The curve plots $y$ against $x$ for one period of the [sampled A04 orbit](../chua-layer-forecast/orbits.json), using separate axis scales. Rebuild the figure from the repository root with `node research/chua_cards/layer_figure.cjs`.

## Contents and sources

| File | Contents |
|---|---|
| [cards.json](cards.json) | All displayed characteristics, exact reference β and period strings, source paths, mesh coverage, frame order and duration |
| [cards.html](cards.html) | Family selector and a video player with a timeline; open from a local repository checkout, preserving relative paths to the images and MP4 |
| [Static cards](../../docs/assets/chua-layer-cards/) | One 1680 × 1278 PNG per reference entry, plus an introductory frame |
| [WebP](../../docs/assets/chua-layer-cards.webp) | 2,074,732 bytes; all 35 frames match the source PNG pixels exactly; 1680 × 1278 |
| [MP4 source](../../docs/assets/chua-layer-cards.mp4) · [video player](../../docs/chua-layer-cards.md#video) | 6,579,895 bytes; H.264, 1280 × 974, 284 seconds; lossy video with native playback controls |
| [media.json](media.json) | Source image hashes, encoding settings, size comparison and verification results |
| [Original GIF](../../docs/assets/chua-layer-cards.gif) | Retained fallback, 5,036,517 bytes |

Both animated formats show a twelve-second introduction, then 34 fixed-camera family cards at eight seconds each: A04 and A01 first, followed by the remaining entries in identifier order. WebP is **58.8% smaller than the GIF**, without changing the PNG pixels, dimensions or timing. It also avoids the GIF's palette quantization. An animated WebP has no native playback timeline; use the MP4 or select individual static cards to navigate directly. The video opens on a separate page and is not loaded by the main README image.

The published player uses a GitHub video attachment of the repository MP4. After changing the video, upload the new MP4 and replace both attachment URLs in `research/chua_cards/render_chua_layer_cards.py`, then regenerate the guide. Publish a file containing the attachment URL through GitHub's web editor and check access without authentication: in this publication, a Git push alone left the draft attachment accessible to its owner but returned 404 to an anonymous reader. The web-editor commit made the same URL publicly accessible. The offline HTML viewer continues to use the MP4 in the local checkout. See the [publication check](video-publication.json).

The original introduction predates the [global comparison](../chua-global/README.md). Its caption about unresolved connections is historical. All 34 representatives are now separated even up to inversion.

The introductory frame and the banner on every family card distinguish the finite catalogue from the [proved infinite cascade of attracting windows](../../docs/chua-infinity-certificate.md). The statement concerns the fixed transect α = 9, m₀ = −8/7, m₁ = −5/7, γ = 0 and the certified β* interval. It uses an interval certificate and the classical sink-cascade theorem; it does not count globally disconnected layer surfaces. This presentation reuses the established proof and does not introduce a new certificate. The family selector opens individual cards directly; the WebP and video begin with the introduction.

The original 32 representative surfaces come from the [README mesh refinement](../chua-layer-atlas/readme-layer-view/README.md). The two additional families, P75 and P85, use the representative roots in `../chua-followup/sheets/beta_01-search.json`, `beta_11-search.json` and `beta_21-search.json`: α = 9, m₁ = −5/7 and m₀ = −8/7 plus −0.0004, 0 and +0.0004. Lines connect these three samples only; no two-dimensional mesh is inferred for them.

The [extended registry](../chua-layer-prediction/extended-family-registry.json) supplies peak and section-return counts. The [knot data](../chua-knot-atlas/README.md) supply refined parameter strings, the section-aligned 60-digit trajectories, classification review and standard embeddings. The producer checks closure, full-period duration, peak and upward x = 0 crossing counts, symmetry labels, common parameters and the central P75/P85 continuation points before rendering. It does not replay the original numerical or diagram audits.

ρ is the transverse spectral radius at the selected reference: squaring the normalized +0.5 half-return multiplier gives 0.25 for symmetric cycles; asymmetric cycles use the full-return multiplier −0.5 and hence ρ = 0.5. These values specify a reference convention, not the stability of all mesh nodes. P65's mesh retains its documented negative half-return representative; its portrait uses the normalized reference from the knot study.

## Reproduction

Use the repository environment with the dependencies documented in the [knot reproduction guide](../chua-knot-atlas/README.md#reproduction). Run locally; the script puts its Matplotlib cache under the repository's ignored `.publication` directory.

```bash
python -m research.chua_cards.render_chua_layer_cards
python -m research.chua_cards.encode_chua_layer_media --video
```

The renderer creates PNG cards, the GIF fallback and the lossless WebP. The media encoder also creates the MP4 when `--video` is supplied. It requires an FFmpeg build with libx264, discovered on PATH or passed with `--ffmpeg PATH`. No additional Python dependency is needed. If a matching lossless WebP already exists, its decoded pixels and timing are verified and reused; pass `--force` to repeat its compression. Reproduction uses existing numerical records. To convert already-rendered cards, run only the second command.

The WebP uses lossless encoding with `quality=80`, `method=4` and `minimize_size=True`. In lossless mode the quality setting controls compression effort, not pixel fidelity. Every decoded frame, timestamp, duration and loop setting is checked. The video uses one frame per second, H.264 CRF 23, Lanczos resizing and keyframes at most eight seconds apart; its complete stream is decoded as a validity check. Library versions can affect encoded file sizes.

For a layout check of selected cards without replacing animations, metadata or the gallery:

```bash
python -m research.chua_cards.render_chua_layer_cards --preview overview A04 E06 S01 P85
```

This writes only the selected PNGs. Run both reproduction commands to synchronize all media after a layout change. The original mesh data, trajectories and knot diagrams are unchanged.

The [reading guide](../../docs/chua-layer-cards.md#reading-a-card) defines the catalogue groups, section, symmetry and knot interpretation. The [manifest](../chua-layer-atlas/manifest.json) covers the producer, data associations and figures. The original images retain the numerical knot labels. The later [interval certificates](../chua-layer-forecast/isotopy_normalized.json) establish ambient isotopy between reconstructed orbits and integer polygons. Separate diagram software identifies the knot names.
