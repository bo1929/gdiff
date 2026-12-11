#!/usr/bin/env python3
"""Print the automatic `gdiff detect` probe grid for one reference and query distance.

The output is a debugging aid; the C++ unit tests are the source of truth for the grid.
"""

import argparse
import sys

LB = 1e-7
UB = 0.5 - 1e-7


def max_probe_stretch(nprobes):
    if nprobes < 2:
        return 2.0
    r = max(nprobes, 4)
    denominator = 2 ** (r + 1) - 1
    first = 1.0 / denominator
    last = (2**nprobes - 1) / denominator
    return (1.0 - first) / (last - first)


def grid_fractions(nprobes, stretch):
    r = max(nprobes, 4)
    denominator = 2 ** (r + 1) - 1
    first = 1.0 / denominator
    return [first + stretch * (((2**j - 1) / denominator) - first) for j in range(1, nprobes + 1)]


def emitted_probes(side, boundary, center, fractions, eps):
    if abs(boundary - center) <= eps:
        print(f"# {side}: side dropped, |boundary - center| <= {eps:g}", file=sys.stderr)
        return
    if side == "low" and not boundary < center:
        print(f"# {side}: side dropped, boundary is not strictly below center", file=sys.stderr)
        return
    if side == "high" and not boundary > center:
        print(f"# {side}: side dropped, boundary is not strictly above center", file=sys.stderr)
        return

    last = None
    for j, fraction in enumerate(fractions, start=1):
        cutoff = boundary + (center - boundary) * fraction
        if not LB <= cutoff <= UB:
            print(f"# {side}: probe {j} dropped, cutoff {cutoff:g} out of range", file=sys.stderr)
            continue
        on_side = cutoff < center if side == "low" else cutoff > center
        if not on_side:
            print(f"# {side}: probe {j} dropped, not strictly on the {side} side", file=sys.stderr)
            continue
        if last is not None and abs(cutoff - last) <= eps:
            print(f"# {side}: probe {j} dropped, within {eps:g} of the previous probe", file=sys.stderr)
            continue
        last = cutoff
        yield j, fraction, cutoff


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("center", type=float, help="whole-query distance d_seq")
    parser.add_argument("lower", type=float, help="low-side boundary (d_floor)")
    parser.add_argument("upper", type=float, help="high-side boundary (d_ceiling)")
    parser.add_argument("--probes", type=int, default=4, help="probes per side (1-16) [4]")
    parser.add_argument("--probe-stretch", type=float, default=1.25, help="stretch of the threshold gaps [1.25]")
    parser.add_argument("--probe-eps", type=float, default=1e-5, help="side-span and probe separation [1e-5]")
    args = parser.parse_args()

    if not 1 <= args.probes <= 16:
        parser.error("--probes must be between 1 and 16")
    if not all(LB <= d <= UB for d in (args.center, args.lower, args.upper)):
        parser.error(f"distances must be in [{LB}, {UB}]")
    if args.lower > args.upper:
        parser.error("lower must be at most upper")
    max_stretch = max_probe_stretch(args.probes)
    if args.probe_stretch < 1.0 or args.probe_stretch >= max_stretch:
        parser.error(f"--probe-stretch must be in [1, {max_stretch:g})")
    if args.probe_eps < 0:
        parser.error("--probe-eps must be non-negative")

    fractions = grid_fractions(args.probes, args.probe_stretch)
    print("side\tprobe\tfraction\tcutoff")
    for side, boundary in (("low", args.lower), ("high", args.upper)):
        for j, fraction, cutoff in emitted_probes(side, boundary, args.center, fractions, args.probe_eps):
            print(f"{side}\t{j}\t{fraction:.9g}\t{cutoff:.12g}")


if __name__ == "__main__":
    main()
