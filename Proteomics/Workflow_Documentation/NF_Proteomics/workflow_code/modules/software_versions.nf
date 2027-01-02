process SOFTWARE_VERSIONS {
    input:
        val(ch_outdir)
        path(versions_file)

    output:
        path "software_versions${params.assay_suffix}.md", emit: software_versions
        path "software_versions${params.assay_suffix}.yaml", emit: software_versions_yaml
        path "software_versions${params.assay_suffix}.json", emit: provenance

    script:
    """
    software_versions.py ${versions_file} software_versions${params.assay_suffix}.md --workflow NF_Proteomics --workflow_version ${workflow.manifest.version} --assay proteomics
    """
}
