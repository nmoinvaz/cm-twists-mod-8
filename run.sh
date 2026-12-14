#!/usr/bin/env bash
# Regenerate everything in results/ and docs/. Needs uv, and PARI's C library for src/c (brew install pari);
# the Python scripts get PARI from cypari2.
set -euo pipefail
cd "$(dirname "$0")"
deps=(--with numpy --with sympy --with cypari2)

# Denis Simon's 2-descent for number fields, as SageMath ships it, for the benchmark only
mkdir -p simon
for f in ell.gp qfsolve.gp resultant3.gp; do
  [ -f "simon/$f" ] || curl -fsSL -o "simon/$f" \
    "https://raw.githubusercontent.com/sagemath/sage/develop/src/sage/ext_data/pari/simon/$f"
done

uv run "${deps[@]}" python src/check.py > results/check.txt
uv run "${deps[@]}" python src/validate.py --max 300000 --jobs 8 > results/validate.txt
uv run "${deps[@]}" python src/bsd.py --max 300000 --jobs 8 > results/bsd.txt
uv run "${deps[@]}" python src/spin.py --max 300000 --jobs 8 > results/spin.txt
uv run "${deps[@]}" python src/quartic.py --max 300000 --jobs 8 > results/quartic.txt
make -C src/c
uv run "${deps[@]}" python src/bench.py --cap 600 --lmax 12 --cmax 16 --jobs 8
python3 src/graph.py
