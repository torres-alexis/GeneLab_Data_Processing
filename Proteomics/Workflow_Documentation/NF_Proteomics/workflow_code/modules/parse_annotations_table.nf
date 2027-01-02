process PARSE_ANNOTATIONS_TABLE {
    tag "Organism: ${organism_sci}"
    cache 'deep'

    input:
    path(annotations_csv, name: 'annotations.csv')
    val(organism_sci)
    val(require_row)

    output:
    env 'gene_annotations_url', emit: gene_annotations_url
    env 'proteome_source', emit: proteome_source
    env 'uniprot_id', emit: uniprot_id

    script:
    def organism_arg = "'" + organism_sci.replace("'", "'\\''") + "'"
    """
    parse_annotations_table.py ${annotations_csv} ${organism_arg} ${require_row}
    set -a
    . ./parsed.env
    set +a
    """
}
