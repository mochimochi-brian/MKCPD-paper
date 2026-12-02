#!/usr/bin/env python3
"""Export the approved cPD palette, model sizes and explicit infinity row.

Reads saved cPD data through the frozen parser; scientific data are not regenerated.
"""
import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

import render_energy_cpd as frozen

ROOT = Path(__file__).resolve().parents[1]


def render(input_path, output, unit='kcal/mol-1', dpi=300, infinity=True,
           model_axis_max=None):
    """Write a new external PNG; model mode uses integer ticks and 1.5x sizes."""
    output = Path(output).resolve()
    if output == ROOT or ROOT in output.parents:
        raise ValueError('Output must be outside the repository')
    if output.exists():
        raise FileExistsError('Output already exists: ' + str(output))
    if unit not in ('kcal/mol-1', 'none'):
        raise ValueError('Unit must be kcal/mol-1 or none')
    if model_axis_max is not None and (not isinstance(model_axis_max, int) or model_axis_max < 1):
        raise ValueError('Model axis maximum must be a positive integer')
    ring_len, dec, dots = frozen.parse_cpd(Path(input_path))
    sentinel = ring_len if infinity else None
    connections = [(key, mult) for key, mult in dec.items()
                   if mult != 0 and key[1] >= 0 and key[3] >= 0
                   and not (key[0] == key[1] and key[2] == key[3])]
    visible = [(b, d, layer) for (b, d, layer), mult in dots.items() if mult > 0]
    points = [(b, d) for b, d, _ in visible]
    points += [point for key, _ in connections for point in (key[:2], key[2:])]
    has_infinity = any(d == sentinel for _, d in points)
    finite = [value for b, d in points for value in ((b,) if d == sentinel else (b, d))]
    if model_axis_max is not None:
        low, high = 0, model_axis_max
        if any(not low <= value <= high for value in finite):
            raise ValueError('Finite coordinates exceed the model axis range')
        unit = 'none'
    else:
        low, high = (min(finite), max(finite)) if finite else (0, ring_len)
        if high == low:
            high = low + 1
    if not all(math.isfinite(v) for v in (low, high)):
        raise ValueError('Axis bounds must be finite')
    infinity_y = high + (high - low) * 0.1
    grid_max = infinity_y if has_infinity else high
    pad = (grid_max - low) * 0.02
    scale = 1.5 if model_axis_max is not None else 1
    with plt.rc_context({'font.size': 10 * scale}):
        fig, ax = plt.subplots(figsize=(6, 6), dpi=dpi)
        ax.set_xlim(low - pad, grid_max + pad)
        ax.set_ylim(low - pad, grid_max + pad)
        ax.set_aspect('equal')
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['bottom'].set_zorder(0)
        ax.spines['left'].set_zorder(0)
        ax.set_axisbelow(True)
        ax.grid(color='lightgrey', lw=0.5)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=8))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
        if model_axis_max is not None:
            ax.set_xticks(range(model_axis_max + 1))
            ax.set_yticks(range(model_axis_max + 1))
        elif has_infinity:
            ax.set_yticks([t for t in ax.get_yticks() if low <= t <= high])
        ax.plot([low, grid_max if model_axis_max is not None else high],
                [low, grid_max if model_axis_max is not None else high],
                color='black', lw=1, zorder=0)
        if has_infinity:
            ax.axhline(infinity_y, color='grey', lw=0.5, linestyle='--')
            ax.text(-0.02, infinity_y, '∞', transform=ax.get_yaxis_transform(),
                    ha='right', va='center')

        def point(b, d):
            return b, infinity_y if d == sentinel else d

        for (b0, d0, b1, d1), mult in connections:
            x0, y0 = point(b0, d0)
            x1, y1 = point(b1, d1)
            ax.plot([x0, x1], [y0, y1], color='red', lw=1,
                    linestyle='-' if mult > 0 else (0, (3, 3)), zorder=4)
        jitter = (ax.get_xlim()[1] - ax.get_xlim()[0]) * 0.003
        for b, d, layer in visible:
            x, y = point(b, d)
            upper = layer == 1
            ax.scatter(x - jitter if upper else x + jitter,
                       y + jitter if upper else y - jitter,
                       s=50 * scale ** 2, marker='^' if d == sentinel else 'o',
                       color='#4467FD' if upper else 'black',
                       edgecolors='white', zorder=3 if upper else 2)
    suffix = '' if unit == 'none' else r' (kcal mol$^{-1}$)'
    ax.set_xlabel('birth' + suffix, fontsize=10 * scale)
    ax.set_ylabel('death' + suffix, fontsize=10 * scale)
    try:
        fig.savefig(output, format='png', bbox_inches='tight', pad_inches=0.05)
    finally:
        plt.close(fig)
    return fig, ax


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path, required=True,
                        help='New PNG outside the repository')
    parser.add_argument('--unit', choices=('kcal/mol-1', 'none'), default='kcal/mol-1')
    parser.add_argument('--dpi', type=int, default=300)
    parser.add_argument('--no-infinity', action='store_true',
                        help='Keep sentinel values on the numeric death axis')
    parser.add_argument('--model-axis-max', type=int,
                        help='Model mode: integer ticks 0..MAX, no units, 1.5x text/marker diameters')
    args = parser.parse_args()
    try:
        render(args.input, args.output, unit=args.unit, dpi=args.dpi,
               infinity=not args.no_infinity, model_axis_max=args.model_axis_max)
    except (ValueError, FileExistsError) as exc:
        parser.error(str(exc))
    print('Saved to', args.output)


if __name__ == '__main__':
    main()
