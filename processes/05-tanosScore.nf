process TANOS_SCORE {

    cpus 1
    memory '8 GB'
    time '1d'

    publishDir "${params.outdir}/tanos", mode: 'copy'

    input:
    path jackknife_treefiles
    path main_tree

    output:
    path "tanos.nwk", emit: nwk
    path "tanos.json", emit: json
    path "tanos_pretty.json"

    script:
    """
    set -euo pipefail
    mkdir -p split

    # Each input file is <taxon>.reps<start>-<end>.trees with one tree per
    # line; line N holds replicate (start + N - 1). TANOS reads one tree per
    # file, so split them out and record taxon -> tree file in a TSV (-f).
    awk '
        FNR == 1 {
            taxon = FILENAME; sub(/\\.reps[0-9]+-[0-9]+\\.trees\$/, "", taxon)
            s = FILENAME; sub(/^.*\\.reps/, "", s); sub(/-.*\$/, "", s); start = s + 0
        }
        {
            out = "split/" taxon ".tree-" (start + FNR - 1) ".nwk"
            print > out; close(out)
            print taxon "\\t" out > "jackknife_trees.tsv"
        }
    ' ${jackknife_treefiles}

    PYTHONPATH="${moduleDir}/../src" python3 -m tanos.calcScore \\
        -m ${main_tree} \\
        -f jackknife_trees.tsv \\
        -n tanos.nwk \\
        -j tanos.json \\
        -p tanos_pretty.json

    # One file per tree adds up fast; drop them once scored.
    rm -rf split jackknife_trees.tsv
    """
}
