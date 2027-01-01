process FRAGPIPE_CONFIG_SETUP {
    tag "${workflow_config.getName()}"

    input:
    val(ch_outdir)
    path(workflow_config)
    path(proteome)

    output:
    path("output/*.workflow"), emit: fragpipe_config
    stdout emit: fragpipe_json

    script:
    def assay_suffix_flag = params.assay_suffix ? "--assay_suffix ${params.assay_suffix}" : ""
    def decoy_prefix = params.philosopher_decoy_prefix ?: 'rev_'
    def custom_workflow_flag = params.fragpipe_workflow_config ? '--custom_workflow' : ''
    def tmt_flag = params.fragpipe_workflow?.startsWith('TMT') ? '--tmt' : ''
    def tmt_extraction_tool_flag = params.fragpipe_workflow?.startsWith('TMT') ?
        "--tmt_extraction_tool ${params.tmt_extraction_tool}" : ''
    """
    fragpipe_config_setup.py \\
        --input ${workflow_config} \\
        --output output/ \\
        --proteome ${proteome} \\
        --decoy_prefix "${decoy_prefix}" \\
        ${custom_workflow_flag} \\
        ${assay_suffix_flag} \\
        ${tmt_flag} \\
        ${tmt_extraction_tool_flag} \\
        --stdout
    """
}
