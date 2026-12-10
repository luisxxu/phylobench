"""Two schematic diagrams for the lab talk: placement, and the held-out test.

Toy trees only; no data is read.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

INK = "#222222"
MUTED = "#8A8A8A"
QUERY = "#D55E00"
SHADE = "#FBE3D3"
MONO = ["Menlo", "DejaVu Sans Mono"]

plt.rcParams.update(
    {
        "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 12,
        "savefig.bbox": "tight",
    }
)

REFERENCE = (((("A", "B"), "C"), ("D", "E")), (("F", "G"), "H"))
WITH_HELD_OUT = (((("A", "B"), "C"), ("D", ("E", "X"))), (("F", "G"), "H"))
SEQS = {
    "A": "ACGTTGCAAGTCGGATCCATGAAC",
    "B": "ACGTTGCAAGTCGAATCCATGAAC",
    "C": "ACGTTGCTAGTCGAATCGATGTAC",
    "D": "ACCTTGGTAGACGTATCGTTGTAC",
    "E": "ACCTTGGTAGACGTTTCGTTGTAG",
    "F": "TCCATGGTCGACGTTTGGTAGTAG",
    "G": "TCCATGGTCGACCTTTGGTAGAAG",
    "H": "TCGATGCTCGACCTATGGTAGAAG",
}
READ_START, READ = 8, "AGACGTTTCGTT"
SEQ_GAP, CHAR_STEP = 0.7, 0.16


def draw_seq(ax, x0, y, seq, color):
    for i, base in enumerate(seq):
        ax.text(
            x0 + i * CHAR_STEP,
            y,
            base,
            ha="center",
            va="center",
            family=MONO,
            fontsize=10.5,
            color=color,
        )


def layout(tree):
    """Rectangular cladogram: {node: (x, y)}, parent map, leaves in order."""
    pos, parent, leaves = {}, {}, []

    def depth(t):
        return 0 if isinstance(t, str) else 1 + max(depth(c) for c in t)

    tip_x = depth(tree)

    def walk(t, x):
        if isinstance(t, str):
            pos[t] = (tip_x, len(leaves))
            leaves.append(t)
            return
        for child in t:
            parent[child] = t
            walk(child, x + 1)
        pos[t] = (x, sum(pos[c][1] for c in t) / len(t))

    walk(tree, 0)
    return pos, parent, leaves


def edge_mid(pos, parent, node):
    (x0, _), (x1, y1) = pos[parent[node]], pos[node]
    return (x0 + x1) / 2, y1


def draw_tree(ax, tree, *, faded=(), labels=True, seqs=False):
    pos, parent, leaves = layout(tree)
    for child, par in parent.items():
        (px, py), (cx, cy) = pos[par], pos[child]
        color = MUTED if child in faded else INK
        ax.plot([px, px, cx], [py, cy, cy], color=color, lw=2, solid_capstyle="butt")
    for leaf in leaves:
        x, y = pos[leaf]
        if labels:
            ax.text(x + 0.15, y, leaf, va="center", color=INK)
        if seqs:
            draw_seq(ax, x + SEQ_GAP, y, SEQS[leaf], INK)
    ax.set_ylim(len(leaves) - 0.3, -1.2)
    ax.axis("off")
    return pos, parent, leaves


def attach(ax, pos, parent, node, label, *, dashed=False, color=QUERY):
    x, y = edge_mid(pos, parent, node)
    style = (0, (3, 2)) if dashed else "-"
    ax.plot([x, x, x + 0.7], [y, y + 0.45, y + 0.45], color=color, lw=2.4, ls=style)
    ax.plot(x, y, "o", color=color, ms=6)
    ax.text(x + 0.8, y + 0.45, label, va="center", color=color, fontsize=11)


def highlight_path(ax, pos, parent, u, v):
    """Shade the path between the edges above u and v; return the nodes it passes."""

    def up(n):
        chain = [n]
        while chain[-1] in parent:
            chain.append(parent[chain[-1]])
        return chain

    up_u, up_v = up(u), up(v)
    lca = next(n for n in up_u if n in up_v)
    side_u, side_v = up_u[: up_u.index(lca) + 1], up_v[: up_v.index(lca) + 1]

    def trace(side):
        pts = [edge_mid(pos, parent, side[0])]
        for child, par in zip(side, side[1:]):
            pts += [(pos[par][0], pos[child][1]), pos[par]]
        return pts

    pts = trace(side_u) + trace(side_v)[::-1]
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color=QUERY, lw=9, alpha=0.22, solid_joinstyle="round", zorder=0)
    return side_u[1:] + side_v[1:-1][::-1]


def panel_title(ax, letter, text):
    ax.text(0, 1.02, letter, transform=ax.transAxes, fontsize=13, fontweight="bold")
    ax.text(0.06, 1.02, text, transform=ax.transAxes, fontsize=12.5, color=INK)


def placement_diagram(out: Path):
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1.45, 1]}
    )
    pos, _, leaves = draw_tree(left, REFERENCE, seqs=True)
    seq_x = pos["A"][0] + SEQ_GAP
    read_x = seq_x + READ_START * CHAR_STEP
    read_y = len(leaves) + 0.25
    draw_seq(left, read_x, read_y, READ, QUERY)
    left.text(read_x - 0.25, read_y, "read", ha="right", va="center", color=QUERY)
    left.add_patch(
        FancyBboxPatch(
            (read_x - CHAR_STEP / 2, -0.6),
            len(READ) * CHAR_STEP,
            len(leaves) + 1.3,
            boxstyle="round,pad=0.02",
            fc="none",
            ec=QUERY,
            lw=1,
            ls=(0, (2, 2)),
        )
    )
    left.set_xlim(-0.2, seq_x + len(SEQS["A"]) * CHAR_STEP + 0.2)
    left.set_ylim(len(leaves) + 0.8, -1.2)
    panel_title(left, "a", "Align the read to the reference alignment")

    pos, parent, leaves = draw_tree(right, REFERENCE)
    xs = [pos[n][0] for n in ("C", "D", "E")]
    right.add_patch(
        FancyBboxPatch(
            (pos[parent[parent["D"]]][0] - 0.25, pos["C"][1] - 0.45),
            max(xs) - pos[parent[parent["D"]]][0] + 0.9,
            3.0,
            boxstyle="round,pad=0.05",
            fc=SHADE,
            ec="none",
            zorder=0,
        )
    )
    attach(right, pos, parent, "E", "read")
    right.text(
        pos["A"][0] + 0.9,
        pos["D"][1] - 0.1,
        "BSCAMPP only searches\nthe subtree near the\nmost similar sequences",
        fontsize=10,
        color=MUTED,
        va="center",
    )
    right.set_xlim(-0.2, pos["A"][0] + 3.2)
    right.set_ylim(len(leaves) - 0.3, -1.2)
    panel_title(right, "b", "Attach it to the best-fitting branch")
    fig.text(
        0.01,
        -0.02,
        "The reference tree is not changed: each read is added on its own.",
        color=MUTED,
        fontsize=10,
    )
    save(fig, out)


def holdout_diagram(out: Path):
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), gridspec_kw={"wspace": 0.25})

    pos, parent, _ = draw_tree(axes[0], WITH_HELD_OUT)
    x, y = pos["X"]
    axes[0].plot(
        [pos[parent["X"]][0], pos[parent["X"]][0], x],
        [pos[parent["X"]][1], y, y],
        color=QUERY,
        lw=2.6,
    )
    axes[0].text(x + 0.15, y, "X", va="center", color=QUERY, fontweight="bold")
    axes[0].set_xlim(-0.2, x + 1.2)
    panel_title(axes[0], "a", "Full GG2 tree: X's position is known")

    pos, parent, _ = draw_tree(axes[1], REFERENCE)
    axes[1].text(
        pos["A"][0] + 0.15,
        8.2,
        "X  (sequence kept,\n     position hidden)",
        color=QUERY,
        va="center",
        fontsize=11,
    )
    axes[1].set_xlim(-0.2, pos["A"][0] + 2.4)
    axes[1].set_ylim(9.0, -1.2)
    panel_title(axes[1], "b", "Remove X: the backbone tree")

    pos, parent, _ = draw_tree(axes[2], REFERENCE)
    attach(axes[2], pos, parent, "E", "true", dashed=True, color=MUTED)
    placed = parent["C"]
    attach(axes[2], pos, parent, placed, "placed")
    passed = highlight_path(axes[2], pos, parent, "E", placed)
    for i, node in enumerate(passed, 1):
        x, y = pos[node]
        axes[2].plot(x, y, "o", color="white", mec=INK, ms=15, zorder=4)
        axes[2].text(x, y, str(i), ha="center", va="center", fontsize=9, zorder=5)
    axes[2].text(
        0,
        8.4,
        f"{len(passed)} edges from the true branch:\ncounted as correct",
        fontsize=11,
        va="center",
        color=INK,
    )
    axes[2].set_ylim(9.0, -1.2)
    axes[2].set_xlim(-0.2, pos["A"][0] + 2.0)
    panel_title(axes[2], "c", "Place X back and count edges")
    fig.text(
        0.01,
        -0.04,
        "Repeated for thousands of held-out sequences. A placement counts as "
        "correct if it lands within 3 edges of the true branch "
        "(each numbered node passed is one edge).",
        color=MUTED,
        fontsize=10,
    )
    save(fig, out)


def save(fig, out: Path):
    fig.savefig(out.with_suffix(".png"), dpi=300)
    fig.savefig(out.with_suffix(".svg"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/figures/lab"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    placement_diagram(args.out / "0a_placement")
    holdout_diagram(args.out / "0b_holdout_test")


if __name__ == "__main__":
    main()
