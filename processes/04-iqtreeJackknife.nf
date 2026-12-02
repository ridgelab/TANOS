process IQTREE_JACKKNIFE {

    tag "${fa.simpleName}-reps${start}-${end}"

    cpus 8
    memory '16 GB'
    time '3d'

    // Run in node-local scratch so IQ-TREE's per-run outputs (.ckp.gz, .log,
    // .iqtree, ...) never touch the shared filesystem; only the combined
    // .trees file is copied back to work/.
    scratch true

    publishDir "${params.outdir}/jackknife/trees", mode: 'link'

    input:
    tuple path(fa), val(start), val(end)
    val model

    output:
    tuple val(start), path("${fa.simpleName}.reps${start}-${end}.trees"), emit: trees

    script:
    """
    set -euo pipefail

    # One tree per line, line N = replicate (start + N - 1).
    out="${fa.simpleName}.reps${start}-${end}.trees"
    : > "\$out"

    for rep in \$(seq ${start} ${end}); do
        pfx="${fa.simpleName}-\${rep}"

        iqtree3 \\
            -nt ${task.cpus} \\
            -mem ${task.memory.toGiga()}G \\
            -s "${fa}" \\
            -t RANDOM \\
            -pre "\$pfx" \\
            -m "${model}" \\
            -fast

        cat "\$pfx.treefile" >> "\$out"
        rm -f "\$pfx".*
    done

    expected=\$(( ${end} - ${start} + 1 ))
    actual=\$(grep -c ';' "\$out")
    if [ "\$actual" -ne "\$expected" ]; then
        echo "Expected \$expected trees in \$out, found \$actual" >&2
        exit 1
    fi
    """
}
