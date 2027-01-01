process CHECK_TECH_REPS {
    tag "${sheet.name}"

    input:
        path(sheet, stageAs: 'input/*')

    output:
        stdout emit: warnings
        path('candidates/*'), emit: candidates, optional: true
        path('tech_reps_selected.csv'), emit: selected, optional: true
        path('tech_reps_selected.tsv'), emit: audit, optional: true

    script:
        def mode = params.fragpipe_workflow?.startsWith('TMT') ? 'tmt' : 'lfq'
        """
        select_tech_reps_by_peptides.py \\
            --mode ${mode} \\
            --input ${sheet} \\
            --check candidates \\
            --output tech_reps_selected.csv \\
            --log tech_reps_selected.tsv
        """
}
