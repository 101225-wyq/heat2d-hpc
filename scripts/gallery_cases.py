"""Solve the plotted cases in C++ and check independent references before plotting."""
import csv
from io import StringIO
import subprocess

import numpy as np
from PIL import Image
from matplotlib.ticker import NullLocator

from gallery_style import (plt, ROOT, DATA, INK, TEAL, RUST, BLUE, MUTED, GRID, HEAT,
                           panel, line_axis, page, save, require)


def solve(build, executable, *args):
    return subprocess.check_output([str(build/("heat2d_"+executable)), *map(str, args)],
                                   text=True, stdin=subprocess.DEVNULL)


def field(stream, nx, ny):
    records = np.genfromtxt(stream, delimiter=",", names=True)
    k = np.arange(nx*ny)
    require(np.array_equal(records["i"], k % nx) and np.array_equal(records["j"], k // nx),
            "unexpected field indexing")
    require(np.isfinite(records["u"]).all(), "nonfinite field")
    return records["u"].reshape(ny, nx)


def pulse(build, out):
    start, step = [field(StringIO(solve(build, "solve", "pulse", 4, s, 1/128)), 5, 5)
                   for s in (0, 1)]
    exact = np.zeros_like(step)
    exact[2, 2] = .5
    exact[[1, 2, 3, 2], [2, 1, 2, 3]] = .125
    require(np.array_equal(step, exact) and np.array_equal(step, field(DATA/"pulse.csv", 5, 5)),
            "pulse disagrees with stencil or archive")
    fig = page("A five-point update by hand",
               "5 × 5 nodes   /   Unit diffusivity   /   Fixed zero edges   /   Δt = 1/128   /   Each neighbor weight is 1/8",
               "EXAMPLE 01",
               "The center retains 0.5. Four neighbors receive 0.125 each. The sum is still 1 after this first step.")
    for left, label, u in ((.122, "Initial pulse", start), (.565, "After one time step", step)):
        ax = fig.add_axes([left, .195, .3, .53])
        panel(ax, label)
        for j in range(5):
            for i in range(5):
                v = float(u[j, i])
                bg, fg = {0.: ("#eff4f7", MUTED), .125: ("#f9b875", INK),
                          .5: (RUST, "white"), 1.: (INK, "white")}[v]
                ax.add_patch(plt.Rectangle((i-.49, j-.49), .98, .98, fc=bg))
                ax.text(i, j, f"{v:g}", ha="center", va="center", color=fg,
                        fontsize=12 if v else 10, weight="bold" if v else "normal")
        ax.set(xlim=(-.5, 4.5), ylim=(4.5, -.5), aspect="equal",
               xticks=range(5), yticks=range(5))
        for side in ax.spines.values():
            side.set_visible(False)
    fig.text(.49, .45, "→", fontsize=28, color=TEAL, ha="center")
    save(fig, out, "pulse")


def layers(build, out):
    x = np.linspace(0, 1, 6)
    fig = page("Transient heating across an interface",
               "Two-layer slab   /   6 × 3 nodes   /   Fixed sides at 100 and 20   /   Insulated top and bottom   /   Δt = 0.002",
               "EXAMPLE 02",
               "Lines join computed nodes. The contact face lies midway between x = 0.4 and 0.6. Both layers have Q / C = 8.")
    ax = line_axis(fig, .102, .63, .23, .505)
    ax.set(xlim=(-.01, 1.01), ylim=(15, 114), xlabel="Position x", ylabel="Temperature")
    ax.axvspan(-.01, .5, fc="#eef4fb", zorder=-1)
    ax.axvspan(.5, 1.01, fc="#e8f7f3", zorder=-1)
    ax.axvline(.5, ls="--", lw=1.4, color=MUTED)
    for center, k, cap, color in ((.25, 1, 4, BLUE), (.75, 4, 1, TEAL)):
        ax.text(center, 106, f"k = {k}     C = {cap}", color=color, ha="center", weight="bold")
    for steps, color, marker in [(1, MUTED, "^"), (10, BLUE, "s"), (50, TEAL, "D"), (100, RUST, "o")]:
        raw = solve(build, "material", "solve", ROOT/"examples/two_layer.csv", steps, .002,
                    "D:100", "D:20", "N:0", "N:0")
        u = field(StringIO(raw), 6, 3)
        require(np.allclose(u, u[0], rtol=0, atol=1e-12) and u[0, 0] == 100 and u[0, -1] == 20,
                "y variation or boundary mismatch in two-layer slab")
        ax.plot(x, u[0], marker=marker, color=color, label=f"{steps:3d}  /  {steps*.002:.3f}")
    require(np.allclose(u[0], [100, 62.628447052071685, 36.78942910678352,
                                27.115111256329556, 23.509617812087232, 20], atol=1e-12, rtol=0),
            "unexpected two-layer solution")
    ax.legend(loc="center left", bbox_to_anchor=(1.05, .53), title="Steps  /  time",
              labelspacing=1.5, prop={"family": "DejaVu Sans Mono", "size": 10.5})
    save(fig, out, "two-layer")


def verification(build, out, work):
    solve(build, "solve", "verify", work)
    raw = np.genfromtxt(work/"convergence.csv", names=True, delimiter=",")
    archive = np.genfromtxt(DATA/"convergence.csv", names=True, delimiter=",")
    n, error = raw["N"], raw["max_error"]
    require(np.array_equal(n, [16, 32, 64, 128]) and np.all(raw["time"] == 1/64)
            and np.all(raw["steps"]*raw["dt"] == 1/64) and np.all(raw["dt"] == 1/(8*n**2))
            and np.array_equal(n, archive["N"]) and np.allclose(error, archive["max_error"],
                                                               rtol=0, atol=1e-12),
            "verification table inconsistent with archive")
    order = np.log2(error[:-1]/error[1:])
    require(np.allclose(order, raw["order"][1:], rtol=0, atol=1e-12)
            and np.all((order >= 1.9) & (order <= 2.1)), "order outside [1.9, 2.1]")
    x = np.linspace(0, 1, 129)
    computed = field(work/"field.csv", 129, 129)
    sine = np.sin(np.pi*x)
    exact = np.outer(sine, sine)*np.exp(-2*np.pi**2/64)
    diff = np.abs(computed-exact)
    require(abs(diff.max()-error[-1]) <= 1e-12, "finest-grid error disagrees with exact field")
    fig = page("A decaying sine mode", "129 × 129 nodes   /   Unit diffusivity   /   t = 1/64   /   Cross section at y = 0.5",
               "VERIFICATION",
               "The two profiles nearly coincide. The second panel resolves the difference at every node on the same line.")
    ax = line_axis(fig, .094)
    panel(ax, "Centerline temperature")
    ax.plot(x, exact[64], color=TEAL, lw=2.7, label="Analytic")
    ax.plot(x[::8], computed[64, ::8], "o", mfc="white", mec=RUST, mew=1.8,
            label="Solver, every 8th node")
    ax.legend(loc="upper center", ncol=2)
    ax.set(xlim=(-.02, 1.02), ylim=(-.03, .94), xlabel="Position x", ylabel="Temperature u")
    ax = line_axis(fig, .583)
    panel(ax, "Absolute error")
    ax.fill_between(x, diff[64]*1e6, color="#f9e6d9")
    ax.plot(x, diff[64]*1e6, color=RUST)
    ax.text(.5, 6.15, f"Peak  {diff.max()*1e6:.5f} × 10⁻⁶", ha="center", weight="bold", color=RUST)
    ax.set(xlim=(-.02, 1.02), ylim=(0, 6.85), xlabel="Position x", ylabel="|Numerical − analytic|  (× 10⁻⁶)")
    save(fig, out, "analytic")
    fig = page("Grid refinement at fixed final time",
               "Sine mode   /   t = 1/64   /   Δt = h²/8   /   N intervals in each direction",
               "VERIFICATION",
               "Halving h also quarters the time step. The combined error is second order. Forward Euler remains first order in time.")
    ax = line_axis(fig, .102, .40, .235, .485)
    panel(ax, "Maximum absolute error")
    ax.loglog(n, error, "-o", color=TEAL, lw=2.5, ms=8, mfc="white", mew=2.4, label="Numerical")
    ax.loglog(n, 2*error[0]*(n[0]/n)**2, "--", color=RUST, label="Reference ∝ h²")
    ax.set_xticks(n, n.astype(int))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set(xlim=(14, 144), ylim=(3e-6, .0012), xlabel="Intervals per axis, N", ylabel="Max |error|")
    ax.legend(loc="lower left")
    ax = fig.add_axes([.554, .217, .402, .525])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    ax.axhspan(.205, .35, color="#e6f5f0")
    for j, values in enumerate([("N", "Steps", "Max |error|", "Order")] + [
            (f"{int(k)}", str(int(k**2/8)), f"{e:.5e}", f"{order[i-1]:.5f}" if i else "—")
            for i, (k, e) in enumerate(zip(n, error))]):
        y = .87-j*.148
        ax.axhline(y-.074, color=GRID, lw=.8)
        for xx, value in zip((.11, .302, .682, .967), values):
            ax.text(xx, y, value, ha="right", va="center", fontsize=10.6,
                    color=TEAL if j == 4 else INK, weight="bold" if j in (0, 4) else "normal",
                    family="DejaVu Sans Mono" if j else "DejaVu Sans")
    ax.text(.018, .047, "Order = log₂ (coarse error / fine error)", color=MUTED)
    save(fig, out, "convergence")


def hotspots(build, work):
    n = 64
    x = np.linspace(0, 1, n+1)
    xx, yy = np.meshgrid(x, x)
    u = np.zeros_like(xx)
    for a, b, amplitude, sigma in ((.295, .47, 1., .067), (.71, .53, .74, .10)):
        u += amplitude*np.exp(-((xx-a)**2+(yy-b)**2)/(2*sigma**2))
    u[[0, -1], :] = 0
    u[:, [0, -1]] = 0
    u /= u.max()
    dt = 1/(8*n*n)
    start = work/"initial.csv"
    with start.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["i", "j", "x", "y", "k", "capacity", "source", "u"])
        for j, i in np.ndindex(u.shape):
            writer.writerow([i, j, x[i], x[j], 1, 1, 0, float(u[j, i])])
    # Each plotted field comes from Heat2D. Advance a separate array with
    # a convex combination of neighboring old values to check every frame.
    fields = []
    for step in range(0, 401, 10):
        result = solve(build, "material", "solve", start, step, dt, *["D:0"]*4)
        measured = field(StringIO(result), n+1, n+1)
        require(np.max(np.abs(measured-u)) <= 1e-12 and measured.min() >= 0
                and measured.max() <= 1, f"two-spot reference mismatch, step {step}")
        fields.append((step, dt*step, measured))
        for _ in range(10 if step < 400 else 0):
            u[1:-1, 1:-1] = .5*u[1:-1, 1:-1] + .125*(
                u[:-2, 1:-1]+u[2:, 1:-1]+u[1:-1, :-2]+u[1:-1, 2:])
    return x, fields


def plane(fig, x, u, top, left=.096):
    ax = fig.add_axes([left, .19, .28, .54])
    panel(ax, top)
    img = ax.pcolormesh(x, x, u, shading="gouraud", cmap=HEAT, vmin=0, vmax=1)
    ax.contour(x, x, u, levels=np.arange(.05, .96, .1), colors="white", alpha=.45, linewidths=.65)
    ax.set(aspect="equal", xlabel="x", ylabel="y", xticks=np.arange(0, 1.01, .25),
           yticks=np.arange(0, 1.01, .25))
    fig.colorbar(img, cax=fig.add_axes([left+.30, .19, .014, .54]))
    return ax


def diffusion(build, out, work):
    x, fields = hotspots(build, work)
    step, t, u = fields[6]
    fig = page("Heat diffusion on a square plate",
               f"Two hot spots   /   65 × 65 nodes   /   Step {step}   /   t = {t:.6f}   /   Fixed zero edges",
               "TEMPERATURE",
               "The color scale is fixed to the initial peak. The surface height shows the same temperature as the map.")
    plane(fig, x, u, "Temperature map")
    ax = fig.add_axes([.475, .132, .485, .67], projection="3d", computed_zorder=False)
    ax.set_box_aspect((1, 1, .63), zoom=1.06)
    ax.view_init(elev=34, azim=-61)
    xx, yy = np.meshgrid(x, x)
    ax.plot_surface(xx, yy, u, rstride=1, cstride=1, lw=.2, edgecolor=(.15, .15, .3, .14),
                    cmap=HEAT, vmin=0, vmax=1)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((.965, .977, .992, 1))
        axis.set_ticks(np.arange(0, 1.01, .5))
        axis.set_tick_params(pad=0, labelsize=10)
        axis.labelpad = 2
    ax.yaxis.set_ticks([.5, 1])
    ax.set(xlim=(0, 1), ylim=(0, 1), zlim=(0, 1), xlabel="x", ylabel="y", zlabel="u")
    save(fig, out, "temperature")

    # A shared palette keeps each temperature the same color across frames.
    palette = Image.new("P", (1, 1))
    ramp = HEAT(np.linspace(0, 1, 156), bytes=True)[:, :3]
    shades = []
    for text in (INK, MUTED, RUST, TEAL, "#fce5d7"):
        rgb = [int(text[i:i+2], 16) for i in (1, 3, 5)]
        shades.extend(np.linspace(rgb, [255]*3, 20).astype(np.uint8))
    palette.putpalette(np.vstack((ramp, shades)).tobytes())
    frames = []
    for step, t, u in fields:
        fig = page("Diffusion of two hot spots",
                   "Unit square    /    65 × 65 nodes    /    Fixed zero edges    /    Unit diffusivity    /    Δt = 1/32,768",
                   "TRANSIENT SOLUTION",
                   "Frames are ten time steps apart. Both panels use the same fixed temperature scale.", dpi=96)
        ax = plane(fig, x, u, "Temperature u", left=.078)
        ax.axhline(.5, color="white", ls=(0, (5, 3)), lw=1.4)
        ax = line_axis(fig, .551, .396, .253, .43)
        panel(ax, "Cross section at y = 0.5")
        ax.plot(x, fields[0][2][32], "--", color=MUTED, lw=1.6, label="Initial")
        ax.fill_between(x, u[32], color="#fce5d7")
        ax.plot(x, u[32], color=RUST, lw=2.8, label="Current")
        ax.set(ylim=(0, 1.2), xlim=(0, 1), xticks=np.arange(0, 1.01, .25),
               yticks=np.arange(0, 1.01, .25), xlabel="x", ylabel="Temperature u")
        ax.legend(loc="upper right", ncol=2)
        fig.text(.545, .141, f"Step {step:3d}    t = {t:.5f}    Peak = {u.max():.3f}",
                 color=TEAL, weight="bold", family="DejaVu Sans Mono", fontsize=11.3)
        fig.canvas.draw()
        img = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3])
        frames.append(img.quantize(palette=palette, dither=Image.Dither.NONE))
        plt.close(fig)
    path = out/"evolution.gif"
    frames[0].save(path, save_all=True, loop=0, append_images=frames[1:],
                   duration=[750]+[120]*(len(frames)-2)+[1200], optimize=False)
    with Image.open(path) as gif:
        require(gif.n_frames == len(fields), "GIF lost a frame")
    print(path, flush=True)


def cases(build, out, work):
    pulse(build, out)
    layers(build, out)
    verification(build, out, work)
    diffusion(build, out, work)
