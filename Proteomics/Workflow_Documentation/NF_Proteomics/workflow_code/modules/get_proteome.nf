process GET_PROTEOME {
    tag "${params.uniprot_id}"

    input:
    val(output_dir)

    output:
    path("*.fa*"), emit: proteome_fasta

    script:
    // Used only if --uniprot_id downloads from UniProt instead of the FASTA in the annotations table.
    // Arabidopsis, human, and mouse use --reviewed. Every other organism does not.
    // --philosopher_reviewed true or false overrides.
    def reviewed_uniprot_ids = ['UP000006548', 'UP000005640', 'UP000000589']
    def uid = params.uniprot_id?.toString()?.toUpperCase()
    def use_reviewed = (params.philosopher_reviewed != null)
        ? params.philosopher_reviewed.toString().toBoolean()
        : (uid in reviewed_uniprot_ids)
    def reviewed_flag = use_reviewed ? '--reviewed' : ''
    def isoforms_flag = params.philosopher_isoforms ? '--isoform' : ''
    def contaminants_flag = params.philosopher_contaminants ? '--contam' : ''
    def contaminants_prefix_flag = (params.philosopher_contaminants && params.philosopher_contaminants_prefix) ? '--contamprefix' : ''
    def nodecoys_flag = params.philosopher_decoys ? '' : '--nodecoys'
    def decoy_prefix_flag = params.philosopher_decoy_prefix && params.philosopher_decoy_prefix != 'rev_' ? "--prefix ${params.philosopher_decoy_prefix}" : ''
    def enzyme_flag = params.philosopher_enzyme && params.philosopher_enzyme != 'trypsin' ? "--enzyme ${params.philosopher_enzyme}" : ''
    def spike_in_flag = params.philosopher_spike_in ? "--add ${params.philosopher_spike_in}" : ''
    
    """
    # Use Philosopher to download and prepare proteome database from UniProt
    # See: https://github.com/Nesvilab/philosopher/wiki/Database
    
    FP_BASE="${params.fragpipe_home ?: ''}"
    if [ -z "\$FP_BASE" ]; then
        FP_BASE=\$(ls -d /fragpipe_bin/fragpipe-*/fragpipe-*/ 2>/dev/null | head -1)
    fi
    [ -z "\$FP_BASE" ] && { echo "ERROR: FragPipe not found under /fragpipe_bin/fragpipe-*/" >&2; exit 1; }
    FP_BASE="\${FP_BASE%/}/"
    PHILO=\$(ls \${FP_BASE%/}/tools/Philosopher/philosopher-v* 2>/dev/null | head -1)
    [ -z "\$PHILO" ] && { echo "ERROR: Philosopher not found" >&2; exit 1; }
    
    "\${PHILO}" workspace --clean
    "\${PHILO}" workspace --init
    "\${PHILO}" database \\
        --id ${params.uniprot_id} \\
        ${reviewed_flag} \\
        ${isoforms_flag} \\
        ${contaminants_flag} \\
        ${contaminants_prefix_flag} \\
        ${decoy_prefix_flag} \\
        ${nodecoys_flag} \\
        ${enzyme_flag} \\
        ${spike_in_flag}
    """
}

