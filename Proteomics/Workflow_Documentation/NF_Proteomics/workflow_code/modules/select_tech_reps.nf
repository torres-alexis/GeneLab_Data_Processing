process SELECT_TECH_REPS {
    tag "${sheet.name}"

    input:
        path(sheet, stageAs: 'input/*')
        path(fragpipe_output)

    output:
        path('tech_reps_selected.csv'), emit: selected
        path('tech_reps_selected.tsv'), emit: audit

    script:
        def mode = params.fragpipe_workflow?.startsWith('TMT') ? 'tmt' : 'lfq'
        """
        select_tech_reps_by_peptides.py \\
            --mode ${mode} \\
            --input "${sheet}" \\
            --psm-dir "${fragpipe_output}" \\
            --output tech_reps_selected.csv \\
            --log tech_reps_selected.tsv
        """
}
