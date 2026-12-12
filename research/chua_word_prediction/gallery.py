"""Standard torus representatives, not sampled Chua trajectories. Run to stdout."""

from math import cos, pi, sin

from model import forecast


def point(p, q, t):
    # Positive sine depth with a counterclockwise major angle gives
    # T(p,-q) in the ordered xyz convention. Screen y increases downward.
    a, b = p * t, q * t
    r = 61 + 27 * cos(b)
    dr = -27 * q * sin(b)
    return (
        r * cos(a),
        -r * sin(a),
        dr * cos(a) - p * r * sin(a),
        -dr * sin(a) - p * r * cos(a),
    )


def half_turn(p, q, i):
    # Cubic Hermite segments. The first and last points are exact seams.
    count = 6
    step = pi / q / count
    commands = []
    for j in range(count):
        t = (i * count + j) * step
        x, y, u, v = point(p, q, t)
        X, Y, U, V = point(p, q, t + step)
        if not j:
            commands.append(f"M{x:.2f} {y:.2f}")
        commands.append(
            f"C{x + u * step / 3:.2f} {y + v * step / 3:.2f} {X - U * step / 3:.2f} {Y - V * step / 3:.2f} {X:.2f} {Y:.2f}"
        )
    return "".join(commands)


def gallery():
    print("""<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="678" viewBox="0 0 1120 678" role="img" aria-labelledby="title description">
<title id="title">Eight predictions from one sequence of words</title>
<desc id="description">Standard diagrams of the predicted torus knots, from the left-handed trefoil to T(5,-11). The paired words always give unknots in the braid model.</desc>
<rect width="1120" height="678" fill="#faf9f5"/>
<g font-family="DejaVu Sans, sans-serif" fill="#162f3a">
<text x="36" y="46" font-size="27" font-weight="bold">One more LR, one more return</text>
<text x="36" y="78" font-size="17">Standard knot diagrams for CRLRRR(LR)ᵐ   ·   S08 and S11 peak counts</text>
<path d="M36 97H1084 M36 367H1084 M36 632H1084" stroke="#c8d3d4"/>""")
    for m in range(1, 9):
        plan = forecast("CRLRRR" + "LR" * m)
        k = (m + 3) // 2
        q = 2 * k + (-1) ** m
        assert plan["knot"] == f"T({k},-{q})"
        x = 164 + 264 * ((m - 1) % 4)
        y = 207 + 264 * ((m - 1) // 4)
        low = "".join(half_turn(k, q, i) for i in range(1, 2 * q, 2))
        high = "".join(half_turn(k, q, i) for i in range(0, 2 * q, 2))
        print(f'<g transform="translate({x} {y})" text-anchor="middle">')
        print('<g fill="none" stroke-linecap="round">')
        print(f'<path d="{low}" stroke="#14827c" stroke-width="3.1"/>')
        print(
            f'<defs><path id="over{m}" d="{high}"/></defs><use href="#over{m}" stroke="#faf9f5" stroke-width="7.5" stroke-linecap="butt"/>'
        )
        print(f'<use href="#over{m}" stroke="#183e58" stroke-width="3.1"/>')
        print("</g>")
        print(f'<text y="117" font-weight="bold" font-size="19">T({k}, −{q})</text>')
        print(
            f'<text y="141" font-size="16" fill="#3c5965">m = {m}   ·   {plan["peaks"]} peaks</text></g>'
        )
    print(
        '<text x="36" y="660" font-size="15">Each paired word of the same length ending in a run of R gives the unknot in the model.</text></g></svg>'
    )


if __name__ == "__main__":
    gallery()
