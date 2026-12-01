include { MODEL_TEST } from './processes/01-iqtreeModelTest.nf'
include { MAIN_TREE } from './processes/02-iqtreeTree.nf'
include { JACKKNIFE_ALIGNMENT } from './processes/03-jackknifeAlignment.nf'
include { IQTREE_JACKKNIFE } from './processes/04-iqtreeJackknife.nf'
include { TANOS_SCORE } from './processes/05-tanosScore.nf'
include { TANOS_CONVERGENCE } from './processes/06-tanosConvergence.nf'

/*
* Pipeline parameters
*/

workflow {

    if (params.replicates < 1) {
        error "params.replicates must be at least 1"
    }
    if (params.reps_per_task < 1) {
        error "params.reps_per_task must be at least 1"
    }

    tree_file = file(params.input_alignment, checkIfExists: true)

    MODEL_TEST(tree_file)

    MODEL_TEST.out.model.view()

    model_ch = MODEL_TEST.out.model.map { model_file ->
        model_file.text.trim()
    }

    MAIN_TREE(tree_file, model_ch)

    JACKKNIFE_ALIGNMENT(tree_file)

    // Group replicates into chunks so each task builds several trees.
    // Fewer tasks = far fewer work/ directories and files on disk.
    def chunk = params.reps_per_task as int
    def rep_chunks = (1..params.replicates).step(chunk).collect { s ->
        tuple(s, Math.min(s + chunk - 1, params.replicates as int))
    }

    jackknife_ch = JACKKNIFE_ALIGNMENT.out.files
        .flatten()
        .flatMap { fa ->
            rep_chunks.collect { s, e -> tuple(fa, s, e) }
        }

    IQTREE_JACKKNIFE(jackknife_ch, model_ch)

    jackknife_treefiles = IQTREE_JACKKNIFE.out.trees
        .map { start, trees -> trees }
        .collect()

    // TANOS taxa-resiliency score on the main tree using all replicates.
    TANOS_SCORE(jackknife_treefiles, MAIN_TREE.out.treefile)

    // TANOS scores for every replicate count 1..N, plus a convergence summary.
    TANOS_CONVERGENCE(
        jackknife_treefiles,
        MAIN_TREE.out.treefile,
        file("${projectDir}/analyze_jackknife_convergence.py")
    )
    TANOS_CONVERGENCE.out.summary.view()
}
