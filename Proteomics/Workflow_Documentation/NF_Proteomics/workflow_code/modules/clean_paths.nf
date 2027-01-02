process CLEAN_PATHS {
    input:
        val(processed_dir)

    output:
        val(processed_dir), emit: processed_dir

    script:
    def processed_dir_arg = "'" + processed_dir.toString().replace("'", "'\\''") + "'"
    def suffix_arg = "'" + params.assay_suffix.replace("'", "'\\''") + "'"
    """
    clean_paths.py \\
        --processed-dir ${processed_dir_arg} \\
        --assay-suffix=${suffix_arg}
    """
}
