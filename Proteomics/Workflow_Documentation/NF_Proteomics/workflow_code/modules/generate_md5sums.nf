process GENERATE_MD5SUMS {
    tag { type }
    cache false

    input:
        tuple val(ch_outdir), val(type), path(processing_info)

    output:
        path("${type}_md5sum.tsv"), emit: md5sum

    script:
        def processed_dir_arg = "'" + ch_outdir.toString().replace("'", "'\\''") + "'"
        def suffix_arg = "'" + params.assay_suffix.replace("'", "'\\''") + "'"
        """
        generate_md5sums.py \\
            --outdir ${processed_dir_arg} \\
            --assay_suffix=${suffix_arg} \\
            --processing-info ${processing_info} \\
            --output-suffix='' \\
            --${type}
        """
}
