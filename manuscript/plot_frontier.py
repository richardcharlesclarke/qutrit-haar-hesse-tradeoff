"""Draw the proved tradeoff, using the exact endpoint probabilities."""
from fractions import Fraction
from pathlib import Path
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

a = (float(Fraction(2, 5)), float(Fraction(1, 2)))
b = (float(Fraction(22, 63)), float(Fraction(11, 18)))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(5.7, 2.55), layout="constrained")
ax.plot([b[0], a[0]], [b[1], b[1]], color="0.65", ls=":", lw=1)
ax.plot([a[0], a[0]], [a[1], b[1]], color="0.65", ls=":", lw=1)
ax.plot([b[0], a[0]], [b[1], a[1]], color="#1c5667", lw=2.25, marker="o", ms=5)
ax.plot(a[0], b[1], marker="x", color="#934926", ms=7, mew=1.5)
for text, xy, delta, align in [
    ("B", b, (-5,6), "right"), ("A", a, (8,0), "left"),
    ("separate maxima", (a[0], b[1]), (-7,7), "right"),
]:
    ax.annotate(text, xy, xytext=delta, textcoords="offset points", ha=align, fontsize=9)
ax.set(xlim=(0.339,0.412), ylim=(0.477,0.636),
       xticks=[.34,.36,.38,.40], yticks=[.50,.55,.60],
       xlabel="Average success on Haar-random pure inputs (H)",
       ylabel="Mean on Hesse states (S)")
ax.xaxis.set_major_formatter(PercentFormatter(1,0))
ax.yaxis.set_major_formatter(PercentFormatter(1,0))
for edge in ("right","top"): ax.spines[edge].set_visible(False)
fig.savefig(Path(__file__).with_name("frontier.pdf"),metadata={"Title":"Sharp Haar–Hesse tradeoff","Author":""})
