#!/usr/bin/env python3
"""Print the automatic `gdiff detect` probe grid for one reference and query distance.

The output is a debugging aid; the C++ unit tests are the source of truth for the grid.
"""

import argparse
import math
import sys

LB = 1e-7
UB = 0.5 - 1e-7


def probe_cutoffs(boundary, center, nprobes):
    """Probes evenly spaced in u = asin(sqrt(d)) between the boundary and the center."""
    u_boundary = math.asin(math.sqrt(boundary))
    u_center = math.asin(math.sqrt(center))
    out = []
    for j in range(1, nprobes + 1):
        fraction = j / (nprobes + 1)
        u = u_boundary + (u_center - u_boundary) * fraction
        out.append((j, fraction, math.sin(u) ** 2))
    return out


def emitted_probes(side, boundary, center, nprobes, side_eps, probe_eps):
    if abs(boundary - center) <= side_eps:
        print(f"# {side}: side dropped, |boundary - center| <= {side_eps:g}", file=sys.stderr)
        return
    if side == "low" and not boundary < center:
        print(f"# {side}: side dropped, boundary is not strictly below center", file=sys.stderr)
        return
    if side == "high" and not boundary > center:
        print(f"# {side}: side dropped, boundary is not strictly above center", file=sys.stderr)
        return

    last = None
    for j, fraction, cutoff in probe_cutoffs(boundary, center, nprobes):
        if not LB <= cutoff <= UB:
            print(f"# {side}: probe {j} dropped, cutoff {cutoff:g} out of range", file=sys.stderr)
            continue
        on_side = cutoff < center if side == "low" else cutoff > center
        if not on_side:
            print(f"# {side}: probe {j} dropped, not strictly on the {side} side", file=sys.stderr)
            continue
        if last is not None and abs(cutoff - last) <= probe_eps:
            print(f"# {side}: probe {j} dropped, within {probe_eps:g} of the previous probe", file=sys.stderr)
            continue
        last = cutoff
        yield j, fraction, cutoff


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("center", type=float, help="whole-query distance d_seq")
    parser.add_argument("lower", type=float, help="low-side boundary (d_floor)")
    parser.add_argument("upper", type=float, help="high-side boundary (d_ceiling)")
    parser.add_argument("--probes", type=int, default=4, help="probes per side (1-16) [4]")
    parser.add_argument("--side-eps", type=float, default=0.001, help="minimum side span [0.001]")
    parser.add_argument("--probe-eps", type=float, default=0.001, help="minimum separation between probes [0.001]")
    args = parser.parse_args()

    if not 1 <= args.probes <= 16:
        parser.error("--probes must be between 1 and 16")
    if not all(LB <= d <= UB for d in (args.center, args.lower, args.upper)):
        parser.error(f"distances must be in [{LB}, {UB}]")
    if args.lower > args.upper:
        parser.error("lower must be at most upper")
    if args.side_eps < 0 or args.probe_eps < 0:
        parser.error("epsilons must be non-negative")

    print("side\tprobe\tu_fraction\tcutoff")
    for side, boundary in (("low", args.lower), ("high", args.upper)):
        for j, fraction, cutoff in emitted_probes(side, boundary, args.center, args.probes, args.side_eps, args.probe_eps):
            print(f"{side}\t{j}\t{fraction:.9g}\t{cutoff:.12g}")


if __name__ == "__main__":
    main()
