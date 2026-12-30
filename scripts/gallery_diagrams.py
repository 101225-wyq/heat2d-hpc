"""Schematics for the fixed-wall halo exchange and current solver families."""
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

from gallery_style import INK, TEAL, BLUE, MUTED, RUST, page, save


def arrow(ax, start, end, color):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", lw=1.7,
                                 mutation_scale=14, color=color, zorder=3))


def decomposition(out):
    fig = page("One-dimensional MPI decomposition",
               "7 interior rows   /   3 ranks   /   Fixed zero boundary   /   Global row indices increase downward",
               "HALO EXCHANGE",
               "Two MPI_Sendrecv calls exchange old temperatures. Only owned rows enter the global result after MPI_Gatherv.")
    ax = fig.add_axes([.044, .125, .912, .665])
    ax.set(xlim=(0, 100), ylim=(0, 52))
    ax.set_axis_off()
    colors = [TEAL, BLUE, RUST]
    ranks = [(1, 3), (4, 5), (6, 7)]
    # One full row of nine nodes per rectangle. Keep global row heights
    # aligned across the three buffers, so every arrow follows one row.
    for rank, ((first, last), left) in enumerate(zip(ranks, (3, 39, 75))):
        color = colors[rank]
        ax.text(left+10.8, 49, f"Rank {rank}    /    {last-first+1} rows", ha="center",
                color=color, va="center", weight="bold", fontsize=12)
        for j in range(first-1, last+2):
            y = 43-4.35*j
            owned = first <= j <= last
            boundary = j in (0, 8)
            if owned:
                fc, fg = color, "white"
            else:
                fc, fg = "#eef3f6", MUTED if boundary else colors[rank+(-1 if j < first else 1)]
            rect = Rectangle((left, y-1.9), 21.6, 3.8, facecolor=fc, edgecolor=fg,
                             lw=1, linestyle="-" if owned or boundary else "--")
            ax.add_patch(rect)
            for i in range(9):
                x = left+1.25+1.32*i
                if i in (0, 8) or boundary:
                    ax.plot(x, y, "s", color=fg, mfc="none", ms=4.3, mew=1)
                else:
                    ax.plot(x, y, "o", color=fg, ms=4.1)
            label = "edge" if boundary else "own" if owned else "halo"
            ax.text(left+16.7, y, f"{j}  {label}", color=fg, ha="center",
                    va="center", fontsize=10.7, weight="bold")
        if rank:
            for j, direction in [(first-1, 1), (first, -1)]:
                y = 43-4.35*j
                start, end = (left-14.4, y), (left, y)
                if direction < 0:
                    start, end = end, start
                arrow(ax, start, end, colors[rank-(direction > 0)])
    ax.text(3, 16, "Colored rows", color=INK, fontsize=11, weight="bold")
    ax.text(3, 12.6, "Updated by their owner", color=MUTED)
    ax.text(3, 6.9, "Dashed rows", color=INK, fontsize=11, weight="bold")
    ax.text(3, 3.5, "Copies from a neighbor", color=MUTED)
    ax.text(75, 41.7, "Open squares", color=INK, fontsize=11, weight="bold")
    ax.text(75, 38.3, "Fixed temperature", color=MUTED)
    ax.text(75, 32.6, "Filled circles", color=INK, fontsize=11, weight="bold")
    ax.text(75, 29.2, "Interior nodes", color=MUTED)
    save(fig, out, "decomposition")


def architecture(out):
    fig = page("From input to a verified temperature field",
               "C++17   /   Numerical paths and the artifacts used to check them",
               "ARCHITECTURE",
               "Hybrid MPI + OpenMP covers fixed and mixed boundaries, including nonuniform grids. Multi-material MPI and OpenMP run separately.")
    ax = fig.add_axes([.044, .125, .912, .67])
    ax.set(xlim=(0, 100), ylim=(0, 54))
    ax.set_axis_off()
    for x, title in [(0, "01    Input"), (28.5, "02    Choose one path"), (78, "03    Verification")]:
        ax.text(x, 51.4, title, color=INK, fontsize=12, weight="bold")

    def card(x, y, w, h, color, title, lines, fill):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=.85",
                                    fc=fill, lw=0))
        ax.add_patch(Rectangle((x, y+.4), .32, h-.8, facecolor=color))
        ax.text(x+1.42, y+h-3.5, title, color=color, fontsize=11.7, weight="bold")
        ax.text(x+1.42, y+h-5.3, "\n".join(lines), color=INK, fontsize=10.5,
                va="top", linespacing=1.5)
    for x in (25.2, 74.6):
        ax.plot([x, x], [8, 41], color=MUTED, lw=1.45)
        for y in (8, 24.5, 41):
            ax.plot(x, y, "o", color=MUTED, ms=4.4)
    ax.plot([22, 25.2], [24.5]*2, color=MUTED, lw=1.5)
    arrow(ax, (74.6, 24.5), (78, 24.5), MUTED)
    for y in (8, 24.5, 41):
        arrow(ax, (25.2, y), (28.5, y), MUTED)
        ax.plot([71.2, 74.6], [y]*2, color=MUTED, lw=1.45)
    card(0, 12, 22, 25, INK, "Case definition", [
        "CLI or material CSV", "Grid and initial field", "Boundary conditions",
        "Thermal properties", "Time step and count"], "#f0f4f7")
    card(28.5, 34.1, 42.7, 13.8, TEAL, "Explicit   /   uniform or stretched", [
        "Forward Euler, two buffers, optional MPI halos",
        "Serial   ·   OpenMP   ·   MPI   ·   Hybrid"], "#e5f5f0")
    card(28.5, 17.6, 42.7, 13.8, BLUE, "Explicit   /   multiple materials", [
        "Face conductance and source per control volume",
        "Serial   ·   OpenMP   ·   MPI"], "#eaf1fc")
    card(28.5, 1.1, 42.7, 13.8, RUST, "Implicit   /   multiple materials", [
        "Backward Euler, PCG and preconditioners",
        "Serial"], "#fcf0e8")
    card(78, 12, 22, 25, INK, "Checks by case", [
        "Analytic solutions", "Grid convergence", "Heat balance", "Serial comparisons",
        "Residual norms"], "#f0f4f7")
    save(fig, out, "architecture")
