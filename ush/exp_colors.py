#!/usr/bin/env python
"""
Experiment colours, shared by melodies-monet.sh (static plots) and generate_website.py
(dashboard), so each experiment has the same colour everywhere.

  - 'color' in experiments.yaml (name or hex) -> used, converted to '#rrggbb'
  - no 'color'  -> next default colour not taken by another experiment
  - black is reserved for the observations
Resolved over ALL experiments in experiments.yaml (file order), so an experiment keeps
its colour when others are skipped for a platform/species.

Bash:  python exp_colors.py experiments.yaml   ->  one "<exp><TAB>#rrggbb" line per experiment
"""
import sys

import yaml
from matplotlib import colormaps
from matplotlib.colors import to_hex

# Default colours, in order of use. Lowercase #rrggbb (to_hex output) so the
# "already used" check compares like with like. No black: kept for the observations.
PALETTE = ["#4269d0", "#ff725c", "#efb118", "#6cc5b0", "#9c6b4e",   # blue, coral, gold, teal, brown
           "#a463f2", "#ff89b7", "#3ca951", "#97bbf5",              # purple, pink, green, light blue
           "#17becf", "#bcbd22", "#8c1d40", "#1a237e",              # cyan, olive, maroon, navy
           "#c51b7d", "#2e7d32", "#6a3d9a", "#7f7f7f"]              # magenta, dark green, dark purple, grey
PALETTE += [c for c in map(to_hex, colormaps["tab20"].colors) if c not in PALETTE]   # overflow only
RESERVED = {"#000000"}                                   # observations


def resolve(experiments):
    """{exp: block (dict or None)} in file order -> {exp: '#rrggbb'}."""
    out, used = {}, set(RESERVED)
    # Pass 1: colours given in experiments.yaml (they take priority)
    for name, x in experiments.items():
        c = x.get("color") if isinstance(x, dict) else None
        if c is None:
            continue
        try:
            h = to_hex(c)                                # 'red' -> '#ff0000', '#4269D0' -> '#4269d0'
        except ValueError:
            print(f"WARNING: {name}: colour {c!r} not recognised, using a default one", file=sys.stderr)
            continue
        if h in used:
            print(f"WARNING: {name}: colour {c!r} ({h}) is already used (another experiment or obs)",
                  file=sys.stderr)
        out[name] = h
        used.add(h)
    # Pass 2: the others get the next free default colour
    free = [c for c in PALETTE if c not in used] or PALETTE
    k = 0
    for name in experiments:
        if name in out:
            continue
        if k == len(free):
            print("WARNING: more experiments than default colours; colours repeat", file=sys.stderr)
        out[name] = free[k % len(free)]
        k += 1
    return out


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        exps = yaml.safe_load(f) or {}
    for name, h in resolve(exps).items():
        print(f"{name}\t{h}")                            # warnings go to stderr, not here