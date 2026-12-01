process TANOS_CONVERGENCE {

    cpus 1
    memory '8 GB'
    time '1d'

    publishDir "${params.outdir}/tanosConvergence", mode: 'copy'

    input:
    path jackknife_treefiles
    path main_tree
    path analyzer_script

    output:
    path "tanos_by_replicates/*_replicates.nwk", emit: trees
    path "tanos_convergence.csv", emit: csv
    path "tanos_convergence.png"
    stdout emit: summary

    script:
    """
    set -euo pipefail

    # Score the main tree with TANOS using replicates 1..k, for k = 1..N.
    PYTHONPATH="${moduleDir}/../src" python3 "${moduleDir}/06-tanosConvergence.py" \\
        ${main_tree} \\
        ${params.replicates} \\
        tanos_by_replicates \\
        ${jackknife_treefiles}

    # Lay the trees out the way the convergence analyzer expects.
    mkdir -p convergence_results
    for tree in tanos_by_replicates/*_replicates.nwk; do
        name=\$(basename "\$tree" .nwk)
        mkdir -p "convergence_results/\$name"
        ln -s "../../\$tree" "convergence_results/\$name/primary_with_support.treefile"
    done

    # TANOS scores are fractions in [0, 1]; scale to percent so the
    # analyzer's thresholds (1%, 50%, 95%) mean what they say.
    python3 "${analyzer_script}" convergence_results \\
        --scale 100 \\
        --csv tanos_convergence.csv \\
        --png tanos_convergence.png
    rm -rf convergence_results
    """
}
