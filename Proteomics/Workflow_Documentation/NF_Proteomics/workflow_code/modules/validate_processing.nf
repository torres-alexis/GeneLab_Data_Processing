process VALIDATE_PROCESSING {
    cache false

    input:
        val(ch_outdir)
        path(processing_info)
        path(raw_md5sum)
        path(processed_md5sum)

    output:
        path("validate_processed_proteomics.log"), emit: validation_log

    script:
        def processed_dir_arg = "'" + ch_outdir.toString().replace("'", "'\\''") + "'"
        def decoy_prefix = (params.philosopher_decoy_prefix != null && params.philosopher_decoy_prefix != '') ? params.philosopher_decoy_prefix : 'rev_'
        def contam_prefix = params.philosopher_contaminants_prefix ?: ''
        def suffix_arg = "'" + params.assay_suffix.replace("'", "'\\''") + "'"
        """
        GL-validate-processed-proteomics-data.py \\
            --outdir ${processed_dir_arg} \\
            --staged \\
            --assay_suffix=${suffix_arg} \\
            --decoy-prefix "${decoy_prefix}" \\
            --contam-prefix "${contam_prefix}" \\
            --output validate_processed_proteomics.log
        """
}
