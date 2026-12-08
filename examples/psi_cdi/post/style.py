"""The figure style: kthviz (Figtree, KTH palette) from the illustrations checkout, and figure/animation savers.

`setup()` applies the style once. Colours: `PALETTE`/`KTH` for lines, `cmap("phase")` for phi, `cmap("signed")`
for psi. Every animation is saved as a GIF (`save_gif`); figures go through kthviz's `save_figure` (PDF + SVG) plus
a PNG for the notebooks (`save`).
"""
import os
import sys

KTHVIZ = os.environ.get("KTHVIZ_PATH", "/lscratch/sieburgh/code/illustrations")
if KTHVIZ not in sys.path:
    sys.path.insert(0, KTHVIZ)

from kthviz import CYCLE, KTH, PALETTE, apply_style, cmap, phase, save_figure  # noqa: E402

__all__ = ["CYCLE", "KTH", "PALETTE", "cmap", "phase", "setup", "save", "save_gif"]


def setup(mode="thesis"):
    """Apply the kthviz rcParams (idempotent)."""
    apply_style(mode=mode)


def save(fig, name, out_dir):
    """`fig` as <out_dir>/<name>.pdf, .svg (kthviz) and .png; returns the PNG path."""
    os.makedirs(out_dir, exist_ok=True)
    save_figure(fig, name, out_dir)
    png = os.path.join(out_dir, name + ".png")
    fig.savefig(png, dpi=200)
    return png


def save_gif(anim, name, out_dir, fps=10):
    """A matplotlib animation as <out_dir>/<name>.gif (Pillow); returns the path."""
    from matplotlib.animation import PillowWriter
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, name + ".gif")
    anim.save(path, writer=PillowWriter(fps=fps))
    return path
