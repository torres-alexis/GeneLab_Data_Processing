process PACKAGE_PROCESSING_INFO {
    cache false

    input:
        path(processing_info)

    output:
        path('processing_info.zip'), emit: zip

    script:
    def clean = params.clean_paths ? '--clean-paths' : ''
    def suffix_arg = "'" + params.assay_suffix.replace("'", "'\\''") + "'"
    """
    package_processing_info.py "${processing_info}" --assay-suffix=${suffix_arg} ${clean}
    """
}
