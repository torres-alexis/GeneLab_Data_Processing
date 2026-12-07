process VALIDATE_PROCESSING {
    input:
        val(ch_outdir)
        path(raw_md5sum)
        path(processed_md5sum)

    output:
        path("validate_processed_proteomics${params.assay_suffix}.log"), emit: validation_log

    script:
        def processed_dir_arg = "'" + ch_outdir.toString().replace("'", "'\\''") + "'"
        def decoy_prefix = (params.philosopher_decoy_prefix != null && params.philosopher_decoy_prefix != '') ? params.philosopher_decoy_prefix : 'rev_'
        def contam_prefix = params.philosopher_contaminants_prefix != null ? params.philosopher_contaminants_prefix : 'contam_'
        """
        GL-validate-processed-proteomics-data.py \\
            --outdir ${processed_dir_arg} \\
            --assay_suffix ${params.assay_suffix} \\
            --decoy-prefix "${decoy_prefix}" \\
            --contam-prefix "${contam_prefix}" \\
            --output validate_processed_proteomics${params.assay_suffix}.log
        """
}
