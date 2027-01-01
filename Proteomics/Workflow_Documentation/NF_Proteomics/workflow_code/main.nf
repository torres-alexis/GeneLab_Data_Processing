params {
    require_bioreplicate: Boolean
    philosopher_reviewed: Boolean?
    philosopher_isoforms: Boolean
    philosopher_contaminants: Boolean
    philosopher_decoys: Boolean
    drop_decoys_contams: Boolean
    keep_decoys_contams: Boolean
    fp_analyst_sample_cvs_full_range: Boolean
    fp_analyst_volcano_display_names: Boolean
    fp_analyst_volcano_show_gene: Boolean
    fp_analyst_zip: Boolean
    clean_paths: Boolean
    skip_vv: Boolean
    post_processing: Boolean
    version: Boolean
    help: Boolean
    helpFull: Boolean
    showHidden: Boolean
}

// main.nf

include { PROTEOMICS } from './workflows/proteomics.nf'
include { POST_PROCESSING as POST_PROCESSING_WORKFLOW } from './workflows/post_processing.nf'
include { validateParameters; paramsHelp } from 'plugin/nf-schema'

workflow {
    main:
        if (params.help || params.helpFull) {
            println paramsHelp(fullHelp: params.helpFull, showHidden: params.showHidden)
            exit 0
        }
        if (params.version) {
            println """${workflow.manifest.name}
Workflow Version: ${workflow.manifest.version}"""
            ch_pub = Channel.empty()
        } else {
            validateParameters()
            if (params.post_processing) {
                POST_PROCESSING_WORKFLOW()
                ch_pub = POST_PROCESSING_WORKFLOW.out.published
            } else {
                PROTEOMICS()
                ch_pub = PROTEOMICS.out.published
            }
        }
    publish:
        published = ch_pub
}

output {
    published {
        path { dest, f -> f >> dest }
    }
}
