"""Generate the repository banner from the finest verified numerical field."""
import argparse
from pathlib import Path
from plot import load_case


def draw(directory, outfile):
    _, _, u = load_case(directory)
    peak = u.max()
    if u.shape != (129, 129) or not (0.73 < peak < 0.74):
        raise ValueError("expected the N=128 sine test at t=1/64")
    parts = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 328" width="1200" height="328" role="img" aria-labelledby="title desc">
<title id="title">Heat2D · Transient heat conduction</title>
<desc id="desc">The computed sine mode at t = 1/64 on a 129 by 129 grid, sampled every fourth node. Height and color show temperature.</desc>
<defs>
 <linearGradient id="bg"><stop stop-color="#091e32"/><stop offset="1" stop-color="#0f3045"/></linearGradient>
 <linearGradient id="temp" gradientUnits="userSpaceOnUse" x1="0" y1="36" x2="0" y2="252">
 <stop stop-color="#ffe7a0"/><stop offset=".3" stop-color="#ffac63"/>
 <stop offset=".52" stop-color="#ed6a4a"/><stop offset=".78" stop-color="#875375"/><stop offset="1" stop-color="#16435a"/></linearGradient>
</defs>
<rect width="1200" height="328" rx="12" fill="url(#bg)"/>
<g font-family="Arial, DejaVu Sans, sans-serif">
<g fill="#71d9cb"><path d="M56 50h48M80 26v48" stroke="#71d9cb" stroke-width="2"/>
<circle cx="80" cy="50" r="8" fill="#ffb369"/><circle cx="56" cy="50" r="4"/><circle cx="104" cy="50" r="4"/><circle cx="80" cy="26" r="4"/><circle cx="80" cy="74" r="4"/></g>
<text x="130" y="56" fill="#b8dddf" font-weight="bold" font-size="16" letter-spacing="3">SCIENTIFIC COMPUTING</text>
<text x="50" y="178" font-weight="bold" font-size="102" letter-spacing="-4" fill="#f9fbfa">Heat<tspan fill="#ffb369">2D</tspan></text>
<text x="56" y="224" fill="#e2f0ef" font-size="26">Transient heat conduction</text>
<text x="56" y="281" fill="#78d6c9" font-size="17" letter-spacing="1.2">C++17   ·   OpenMP   ·   MPI   ·   AVX2</text>''']

    def xy(i, j):
        return 841 + 2.40*(i-j), 131 + 0.69*(i+j) - 184*u[j, i]/peak

    def coord(i, j):
        x, y = xy(i, j)
        return f"{x:.1f},{y:.1f}"

    # Painter's order from the far corner. The height gradient is shared by all faces.
    parts.append('<g fill="url(#temp)" stroke="#10304a" stroke-width="0.85" stroke-linejoin="round">')
    for j in range(0, 128, 4):
        for i in range(0, 128, 4):
            corners = [(i, j), (i+4, j), (i+4, j+4), (i, j+4)]
            parts.append('<path d="M' + ' '.join(coord(*p) for p in corners) + 'Z"/>')
    parts.append(f'''</g>
<path d="M533.8 219.3L841 307.6 1148.2 219.3" stroke="#70cbc8" fill="none" stroke-width="1.3"/>
<path d="M851 34H925L946 55" stroke="#c9dfdf" fill="none"/>
<text x="954" y="61" fill="#fff1ce" font-size="17">max u = {peak:.5f}</text>
<text x="1150" y="290" font-size="15" text-anchor="end" fill="#c9dfdf">N = 128   /   t = 1/64</text>
</g></svg>''')
    outfile.write_text("\n".join(parts) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("validation", type=Path)
    parser.add_argument("svg", type=Path)
    args = parser.parse_args()
    draw(args.validation, args.svg)
