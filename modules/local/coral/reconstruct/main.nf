process CORAL_RECONSTRUCT {
    tag "$meta.id"
    label 'process_medium'

    container "docker.io/robertaforsyth/coral:3.0.0-chm13-847f3d4"

    input:
    tuple val(meta), path(seeds), path(cn_seg), path(bam), path(bai)

    output:
    tuple val(meta), path("reconstruct"), emit: reconstruction
    tuple val(meta), path("reconstruct/*_amplicon*_graph.txt"), emit: graphs, optional: true
    tuple val(meta), path("reconstruct/*_amplicon*_cycles.txt"), emit: cycles, optional: true
    tuple val(meta), path("reconstruct/*_amplicon_summary.txt"), emit: summary, optional: true
    tuple val(meta), path("reconstruct/*_reconstruct.log"), emit: log, optional: true
    tuple val("${task.process}"), val('coral'), eval("python -c 'import importlib.metadata as m; print(m.version(\"CoRAL\"))'"), topic: versions, emit: versions_coral

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "CORAL_RECONSTRUCT does not support Conda. Please use Docker / Singularity / Apptainer instead."
    }
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // CoRAL derives its output directory by splitting --output-prefix on '/', and
    // AmpliconClassifier pairs graph/cycles/summary by prefix within one directory.
    //
    // Pyomo checks the solver with `scip --version` under a fixed 2 s timeout the first time
    // CoRAL solves, which on a busy node can be the first exec of scip from the image; the
    // TimeoutExpired then kills a run that is already hours in. CoRAL reloads its chimeric
    // alignment pickle when rerun in place, so retrying repeats only the graph and the solve.
    // Any other error fails at once. stderr goes through a file so it can be checked.
    """
    mkdir -p reconstruct

    for attempt in 1 2 3; do
        status=0
        coral reconstruct \\
            --lr-bam ${bam} \\
            --cnv-seed ${seeds} \\
            --cn-seg ${cn_seg} \\
            --output-prefix reconstruct/${prefix} \\
            ${args} \\
            2>| coral_reconstruct.err || status=\$?
        cat coral_reconstruct.err >&2
        if [ \$status -eq 0 ] || ! grep -q 'TimeoutExpired: Command' coral_reconstruct.err || ! grep -q -- '--version' coral_reconstruct.err; then
            break
        fi
        echo "CoRAL: the solver version check timed out (attempt \$attempt of 3); retrying" >&2
        scip --version > /dev/null 2>&1 || true
    done
    [ \$status -eq 0 ] || exit \$status

    # Pyomo's solver model dumps; nothing downstream reads them
    rm -rf reconstruct/models
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // meta.stub_fail_reconstruct, set only by the ECDNA test, fails the task like a CoRAL error
    def fail_cmd = meta.stub_fail_reconstruct ? "exit 1" : ""
    """
    ${fail_cmd}
    mkdir -p reconstruct
    touch reconstruct/${prefix}_amplicon1_graph.txt
    touch reconstruct/${prefix}_amplicon1_cycles.txt
    touch reconstruct/${prefix}_amplicon_summary.txt
    touch reconstruct/${prefix}_reconstruct.log
    """
}
