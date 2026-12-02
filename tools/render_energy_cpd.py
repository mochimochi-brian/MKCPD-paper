#!/usr/bin/env python3
"""Energy figure renderer derived from programs/MK_CPD_Image_v2.py.

Preserves the manuscript layer geometry and styling. Reads the full decimal
header, labels kcal/mol, and marks the death sentinel as infinity.
The frozen original remains available for historical image comparisons.

cpd_layer_visualizer.py

Quick-and-dirty Python clone of the JavaScript *layer mode* view of the original
cPD Visualizer.  It consumes the same textual output file, builds the geometry
and multiplicity dictionaries, then draws the layer-mode grid, jittered points,
and connecting segments with Matplotlib.

Colour gradients are *not* reproduced – only a minimal colour scheme is used:
    •   blue circles  : n == 1  (upper layer)
    •   black circles : n == 0  (lower layer)
    •   red segment   : multiplicity > 0  (solid)
    •   red dashed    : multiplicity < 0

Jitter is applied to points to avoid complete overlap, with minimal offset.

Usage
-----
$ python cpd_layer_visualizer.py path/to/output.txt [--dpi 300] [--no-show]

The script writes *<input>_layer.png* next to the input file and (unless
--no-show is given) pops up an interactive window.
"""
from __future__ import annotations

import argparse
import re
import math
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# Pattern to capture five numeric fields: birth0, death0, birth1, death1, multiplicity
FLOAT_PATTERN = r"(-?[0-9]+(?:\.[0-9]+)?)"
CONN_RE = re.compile(rf"{FLOAT_PATTERN} {FLOAT_PATTERN} {FLOAT_PATTERN} {FLOAT_PATTERN} {FLOAT_PATTERN}")


def parse_cpd(path: Path):
    text = path.read_text()
    try:
        header, main = text.split("! HeaderEnd:")
    except ValueError:
        raise ValueError("File does not contain '! HeaderEnd:' marker – wrong format?")

    # Number of rungs defines grid range
    m_len = re.search(r"^! NumRungs:\s*(\S+)\s*$", header, re.MULTILINE)
    if not m_len:
        raise ValueError("Missing '! NumRungs:' line")
    ring_len = float(m_len.group(1))
    if not math.isfinite(ring_len) or ring_len <= 0:
        raise ValueError("Energy display bound must be positive and finite")

    # Parse connection lines
    dec: dict[tuple[int, int, int, int], float] = {}
    for m in CONN_RE.finditer(main):
        b0, d0, b1, d1, mult = map(float, m.groups())
        #b0, d0, b1, d1 = map(int, (b0, d0, b1, d1))
        # Only handle sentinel -1 for wrap; otherwise keep coordinates
        if d0 == -1:
            b0 = ring_len
        if d1 == -1:
            b1 = ring_len
        key = (b0, d0, b1, d1)
        dec[key] = dec.get(key, 0) + mult

    # Aggregate dot multiplicities
    dots: dict[tuple[int, int, int], float] = {}
    for (b0, d0, b1, d1), h in dec.items():
        if h == 0:
            continue
        if d0 != -1:
            dots[(b0, d0, 0)] = dots.get((b0, d0, 0), 0) + h
        if d1 != -1:
            dots[(b1, d1, 1)] = dots.get((b1, d1, 1), 0) + h

    return ring_len, dec, dots


def plot_layer_mode(ring_len: float, dec: dict, dots: dict, dpi: int = 150,
                    out: Path | None = None, show: bool = True):
    grid_max = ring_len
    fig, ax = plt.subplots(figsize=(6, 6), dpi=dpi)

    # Set axis limits exactly 0..ring_len, standard orientation
    pad = grid_max * 0.02
    ax.set_xlim(-pad, grid_max + pad)
    ax.set_ylim(-pad, grid_max + pad)
    ax.set_aspect('equal')
    x_min, x_max = ax.get_xlim()
    width  = x_max - x_min

    # Hide top and right borders
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    # Set bottom and left borders to be visible
    ax.spines['bottom'].set_zorder(0)
    ax.spines['left'].set_zorder(0)

    # Draw grid and main diagonal
    for i in range(math.floor(grid_max) + 1):
        ax.axhline(i, color='lightgrey', lw=0.5, zorder=0)
        ax.axvline(i, color='lightgrey', lw=0.5, zorder=0)
    ax.plot([-pad, grid_max], [-pad, grid_max], color='black', lw=1, zorder=0)

    # Direct mapping from birth/death to coordinates
    def pt(b: int, d: int) -> tuple[int, int]:
        return (b, d)

    # Draw connections as red lines
    for (b0, d0, b1, d1), h in dec.items():
        if d0 < 0 or d1 < 0 or (b0 == d0 and b1 == d1):
            continue
        x0, y0 = pt(b0, d0)
        x1, y1 = pt(b1, d1)
        ls = '-' if h > 0 else (0, (3, 3))
        ax.plot([x0, x1], [y0, y1], color='red', lw=1, linestyle=ls, zorder=4)

    # Draw jittered dots, larger size, clipped off axes
    frac = 0.003
    jitter = width * frac
    size = 50
    for (b, d, n), mult in dots.items():
        #重複度が負の値なら描画しない
       # print(mult)
        if mult <= 0:
            continue
        
        elif n == 1:
            x_j, y_j = pt(b, d)[0] - jitter, pt(b, d)[1]+ jitter
            ax.scatter(x_j, y_j, s=size, color='blue', edgecolors='white', zorder=3)
# ② 次に黒点だけ
        elif n == 0:
            x_j, y_j = pt(b, d)[0] + jitter, pt(b, d)[1] - jitter
            ax.scatter(x_j, y_j, s=size, color='black', edgecolors='white', zorder=2)

    ax.set_xlabel('Birth energy (kcal/mol)')
    ax.set_ylabel('Death energy (kcal/mol)')
    # Only the death axis has an infinity sentinel. Keep finite coordinates intact.
    ticks = [t for t in ax.get_yticks() if 0 <= t < grid_max - 0.07 * grid_max]
    ax.set_yticks(ticks + [ring_len])
    ax.set_yticklabels([f'{t:g}' for t in ticks] + [r'$\infty$'])
    ax.set_title('cPD layer-mode plot')

    if out:
        fig.savefig(out)
    if show:
        plt.show()
    plt.close(fig)
    return fig, ax


def main():
    parser = argparse.ArgumentParser(
        description='Render layer-mode cPD plot with matplotlib.')
    parser.add_argument('input', type=Path,
                        help='path to output file produced by cPD')
    parser.add_argument('--dpi', type=int, default=150)
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()

    ring_len, dec, dots = parse_cpd(args.input)
    out_png = args.input.with_suffix('').with_name(
        args.input.stem + '_layer.png')
    plot_layer_mode(ring_len, dec, dots,
                    dpi=args.dpi,
                    out=out_png,
                    show=not args.no_show)
    print(f'Saved to {out_png}')


if __name__ == '__main__':
    main()
