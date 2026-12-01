#!/usr/bin/env python3
"""Print the automatic `gdiff detect` probe grid for one reference and query distance.

This mirrors `probe_fractions` and `side_cutoffs` in src/detect.hpp: the low side starts at the
estimable floor, the high side at the window ceiling, and every probe moves a fixed fraction of
the way toward the whole-query distance `center`. The output is a debugging aid; the C++ unit
tests are the source of truth for the grid.
"""

import argparse

LB = 1e-7
UB = 0.5 - 1e-7


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=float, help="whole-query distance d0")
    parser.add_argument("lower", type=float, help="low-side anchor (d_floor)")
    parser.add_argument("upper", type=float, help="high-side anchor (d_ceiling)")
    parser.add_argument("--probes", type=int, default=4, help="probes per side (1-16)")
    args = parser.parse_args()

    if not 1 <= args.probes <= 16:
        parser.error("--probes must be between 1 and 16")
    if not all(LB <= d <= UB for d in (args.center, args.lower, args.upper)):
        parser.error(f"distances must be in [{LB}, {UB}]")
    if args.lower > args.upper:
        parser.error("lower must be at most upper")

    # With four probes the distances from each anchor are 1, 3, 7 and 15 parts out of 31.
    denominator = 2 ** (max(args.probes, 4) + 1) - 1
    print("side\tprobe\tfraction_from_anchor\tcutoff")
    for side, anchor in (("low", args.lower), ("high", args.upper)):
        previous = None
        for j in range(1, args.probes + 1):
            numerator = 2**j - 1
            cutoff = anchor + (args.center - anchor) * (numerator / denominator)
            on_side = cutoff < args.center if side == "low" else cutoff > args.center
            if on_side and cutoff != previous:
                print(f"{side}\t{j}\t{numerator}/{denominator}\t{cutoff}")
                previous = cutoff


if __name__ == "__main__":
    main()
