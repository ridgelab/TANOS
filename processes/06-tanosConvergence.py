#!/usr/bin/env python3
"""
Score the main tree with TANOS once per replicate count k = 1..N.

Jackknife trees are read once from <taxon>.reps<start>-<end>.trees files (one
tree per line; line N holds replicate start + N - 1). For each k, the main tree
is scored with tanos' own Tree.scoreResiliency using replicates 1..k of every
taxon, and written to <outdir>/<k>_replicates.nwk with the taxa-resiliency
score as each scored internal node's label (the root and nodes without
grandchildren, which TANOS does not really score, are left unlabelled).

Usage:
    PYTHONPATH=src python3 06-tanosConvergence.py MAIN_TREE N OUTDIR TREES...
"""

import re
import sys
from pathlib import Path

from tanos.tree import Tree

TREES_RE = re.compile(r"^(?P<taxon>.+)\.reps(?P<start>\d+)-(?P<end>\d+)\.trees$")


def read_newick(path):
    with open(path) as fh:
        return ''.join(line.rstrip('\n') for line in fh)


def load_jackknife_trees(paths):
    """Return {taxon: {replicate: Tree}}."""
    trees = {}
    for path in map(Path, paths):
        m = TREES_RE.match(path.name)
        if m is None:
            sys.exit(f"ERROR: unexpected jackknife tree filename: {path.name}")
        taxon, start = m.group("taxon"), int(m.group("start"))
        lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
        for offset, nwk in enumerate(lines):
            rep = start + offset
            trees.setdefault(taxon, {})[rep] = Tree(newick=nwk, name=f"{taxon}-{rep}")
    return trees


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main_tree_path, n_reps, outdir = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
    outdir.mkdir(parents=True, exist_ok=True)

    main_nwk = read_newick(main_tree_path)
    taxa = set(Tree(newick=main_nwk, name="main").getLeafLabels())
    trees = load_jackknife_trees(sys.argv[4:])

    # Same checks calcScore does: taxa match the main tree, and every taxon
    # has every replicate 1..N.
    if set(trees) != taxa:
        missing = sorted(taxa - set(trees))
        extra = sorted(set(trees) - taxa)
        sys.exit(f"ERROR: jackknife taxa do not match the main tree "
                 f"(missing: {missing}, unexpected: {extra})")
    for taxon, reps in trees.items():
        absent = [r for r in range(1, n_reps + 1) if r not in reps]
        if absent:
            sys.exit(f"ERROR: taxon {taxon} is missing replicates {absent}")

    for k in range(1, n_reps + 1):
        taxa_x_trees = {t: [reps[r] for r in range(1, k + 1)] for t, reps in trees.items()}
        mt = Tree(newick=main_nwk, name=f"main-{k}")
        mt.scoreResiliency(taxa_x_trees)
        mt.replaceInternalLabelsWithOtherValue("taxa-resiliency")
        # TANOS fixes the root at 0 and nodes without grandchildren at 1; those
        # are not real scores, so leave them unlabelled to keep them out of
        # the convergence statistics.
        for node in mt.generateNodesViaDepthFirstTraversal():
            if node.hasChildren() and not node.hasGrandChildren():
                node.label = ''
        mt.root.label = ''
        (outdir / f"{k}_replicates.nwk").write_text(mt.getNewick())
        print(f"scored {k}/{n_reps}", file=sys.stderr)


if __name__ == "__main__":
    main()
