# Illustration data

Small measured datasets used by [the animation renderer](../../survey/render_animations.py). They permit regenerating the GIFs without a GPU or the large results archive.

| File | Contents | Source in the full archive |
|---|---|---|
| `classic_trajectory.npz` | Saved time and state coordinates of the classic double scroll | `outputs/classic_trajectory.npz`, unchanged |
| `extent_candidates.npz` | All 2,249 repeated candidates; columns α, β, m₀, m₁ | `outputs/extent/verified.npz`, filtered by `(classes == 4).any(axis=1)` |
| `expanded_candidates.npz` | All 1,832 repeated adaptive candidates in the expanded domain | `outputs/expanded/verified.npz`, filtered by the same class-4 union criterion |
| `window_regular_mesh.npz` | Full vertices and triangle indices of the local near-zero/nonpositive-LLE surface | `outputs/detailed/window_regular_mesh.npz`, unchanged |

No interpolation, smoothing or random downsampling is added when preparing these files. The mesh itself is marching cubes at level 0.5 of the binary regular-node criterion, clipped at the local scan box. See the main methods document for that criterion and its limits.

The GIFs move an orthographic camera smoothly through a 60-degree horizontal arc and back over 24 seconds. Elevation stays at 23 degrees and roll at zero, so the view never tumbles or turns upside down. The sinusoidal sweep slows to a stop at each end and loops continuously. A shared palette keeps colors stable between frames. State or parameter values are never animated. The plotting box gives differently scaled coordinate ranges comparable visual lengths; Euclidean distances in the rendered image therefore are not physical distances in parameter space.

Follow the [CPU setup](../../survey/README.md#render-the-saved-data) and run `python -m survey.render_animations` from the repository root. The command writes four GIFs, their poster frames and `animations.json` to `outputs/preview/` by default. Use `--frames`, `--fps` and `--sweep` to change the default 240 frames, 10 fps and 60-degree sweep. The [original rendering record](animations.json) preserves the published camera settings and file sizes.

## Archived views

| Survey | Rotation | Report plot |
|---|---|---|
| Classic circuit | [Double scroll](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/trajectory-rotation.gif) | |
| Local scan | [Window](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/window-rotation.gif) | [Detailed survey](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/findings.png) |
| Wide scan | [Candidate set](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/extent-rotation.gif) | [Extent](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/wide_extent.png) |
| Adaptive scan | [Expanded candidate set](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/expanded-rotation.gif) | [Comparison](https://raw.githubusercontent.com/Griboedow/chua-gpu-atlas/8617765ae628f7deabf0d848b4d3e7249ca9a45c/docs/assets/expanded_extent.png) |
