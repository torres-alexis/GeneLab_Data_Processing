process FILTER_TECH_REPS {
    tag "${sheet_file.name}"

    input:
        val ch_outdir
        path sheet_file, stageAs: 'input/*'

    output:
        path("original/*"), emit: original
        path('filtered_*'), emit: filtered
        path('publish/filtered_*'), emit: filtered_publish, optional: true
        path('tech_reps_dropped.tsv'), emit: drop_log, optional: true

    script:
    def mode = params.fragpipe_workflow?.startsWith('TMT') ? 'tmt' : 'lfq'
    """
    mkdir -p original
    cp ${sheet_file} original/

    filtered="filtered_\$(basename ${sheet_file})"
    filter_tech_reps.py \\
        --mode ${mode} \\
        --input ${sheet_file} \\
        --output "\$filtered" \\
        --drop-log tech_reps_dropped.tsv \\
        --publish-if-changed "publish/\$filtered"
    """
}
