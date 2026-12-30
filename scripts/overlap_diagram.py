"""Draw a three-rank halo exchange for a five-point stencil."""
import argparse
from pathlib import Path


def diagram():
    ink, muted, blue = "#18334a", "#486174", "#175a9a"
    svg = ['''<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="660"
 viewBox="0 0 1080 660" role="img" aria-labelledby="title desc">
<title id="title">Heat2D halo exchange and computation on rank 1</title>
<desc id="desc">Rank 1 owns rows 5 to 8. It receives ghost rows 4 and 9 while
updating rows 6 and 7. It updates rows 5 and 8 after MPI_Waitall.
Upward messages use tag 0 and downward messages use tag 1.</desc>
<defs><marker id="head" viewBox="0 0 10 10" refX="9" refY="5"
 markerWidth="5" markerHeight="5" orient="auto">
<path d="M0 0 L10 5 L0 10 Z" fill="#486174"/></marker></defs>
<rect width="1080" height="660" fill="#ffffff"/>
<g font-family="DejaVu Sans, Arial, sans-serif">''']

    def label(x, y, text, size=16, color=ink, bold=False):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="middle" font-size="{size}" '
                   f'fill="{color}" font-weight="{700 if bold else 400}">{text}</text>')

    def box(x, y, w, h, fill):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="7" fill="{fill}"/>')

    def arrow(x1, y1, x2, y2):
        svg.append(f'<path d="M{x1} {y1} L{x2} {y2}" stroke="{muted}" '
                   'stroke-width="2.5" marker-end="url(#head)"/>')

    label(540, 47, "Which rows can rank 1 update during halo exchange?", 29, bold=True)
    label(540, 81, "Heat2D   /   12 interior rows, 3 MPI ranks, 4 rows each. Global row numbers increase downwards.", 17, muted)
    for x, title in [(136, "Global ownership"), (593, "Rank 1 current buffer"),
                     (898, "Rank 1 next buffer")]:
        label(x, 134, title, 19, bold=True)

    for rank, y in enumerate((200, 356, 512)):
        box(32, y - 58, 208, 116, "#dcecff" if rank == 1 else "#edf2f6")
        label(136, y - 6, f"Rank {rank}", 21, bold=True)
        label(136, y + 24, f"Owns rows {4*rank + 1}–{4*rank + 4}", 17, muted)

    # Message directions refer to global row order. The sloped arrows connect
    # each sender to the corresponding receive slot on the other rank.
    for row, y1, y2, caption_y in [(4, 172, 216, 170), (5, 272, 228, 285),
                                  (8, 440, 484, 435), (9, 540, 496, 552)]:
        incoming = row in (4, 9)
        arrow(246 if incoming else 464, y1, 464 if incoming else 246, y2)
        direction = "tag 1 down" if y2 > y1 else "tag 0 up"
        label(355, caption_y, f"Row {row}  ·  {direction}", 16, muted, True)

    for row in range(4, 10):
        y = 216 + (row - 4) * 56
        ghost = row in (4, 9)
        edge = row in (5, 8)
        box(470, y - 25, 246, 50, "#dcecff" if ghost else "#edf2f6")
        label(496, y + 6, str(row), 18, bold=True)
        if ghost:
            label(610, y + 6, f"Ghost from rank {0 if row == 4 else 2}", 17, blue)
            continue
        label(610, y + 6, "Owned edge" if edge else "Owned interior", 17)
        arrow(722, y, 742, y)
        box(748, y - 25, 300, 50, "#ffefd4" if edge else "#d9f4eb")
        if edge:
            label(898, y + 6, f"After wait · needs ghost {4 if row == 5 else 9}", 16, "#894509", True)
        else:
            label(898, y + 6, f"Before wait · reads {row-1}–{row+1}", 16, "#006053", True)

    box(32, 590, 1016, 48, ink)
    label(540, 620, "Irecv + Isend   →   Update 6 and 7   →   MPI_Waitall   →   Update 5 and 8   →   Swap buffers",
          16, "#ffffff", True)
    return "\n".join(svg + ["</g></svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    (args.directory / "partition.svg").write_text(diagram(), encoding="utf-8")
