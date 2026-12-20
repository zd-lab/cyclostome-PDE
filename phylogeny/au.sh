#!/usr/bin/env bash
set -euo pipefail
# Run from a clean directory with the two AU alignments and deduplicated candidate trees.
iqtree3 -s nid.faa -st AA -T 2 -seed 24501215 -pre nid.AU_final -m LG+F+G4 -z nid.distinct.tre -n 0 -zb 10000 -au -wsl
iqtree3 -s sema6.faa -st AA -T 2 -seed 24501215 -pre sema6.AU_final -m LG+F+G4 -z sema6.distinct.tre -n 0 -zb 10000 -au -wsl
