include { CLEAN_PATHS } from '../modules/clean_paths.nf'
include { PACKAGE_PROCESSING_INFO } from '../modules/package_processing_info.nf'
include { GENERATE_MD5SUMS } from '../modules/generate_md5sums.nf'
include { VALIDATE_PROCESSING } from '../modules/validate_processing.nf'

def as_list(x) {
    if (x == null) return []
    if (x instanceof Collection && !(x instanceof CharSequence)) return x as List
    return [x]
}

def dest_file(root, dir, f) {
    return ["${root}/${dir}/${f.baseName}${params.assay_suffix}.${f.extension}".toString(), f]
}

def pub(ch, root, dir) {
    return ch.combine(root).combine(channel.value(dir)).flatMap { row ->
        def items = as_list(row)
        def d = items[-1]
        def r = items[-2]
        as_list(items[0]).collect { f -> dest_file(r, d, f) }
    }
}

// nextflow run main.nf --post_processing true ...
workflow POST_PROCESSING {
    main:
        results_dir = (params.results_dir ?: params.accession ?: 'results').toString()
        processed_dir = file("${params.output_dir}/${results_dir}", glob: false).normalize()
        ch_processed_directory = Channel.fromPath(processed_dir, type: 'dir', checkIfExists: true, glob: false)
        ch_processing_info = Channel.fromPath(processed_dir.resolve('processing_info'), type: 'dir', checkIfExists: true, glob: false)

        if( params.clean_paths ) {
            CLEAN_PATHS( channel.value(processed_dir) )
            ch_processed_dir = CLEAN_PATHS.out.processed_dir
        } else {
            ch_processed_dir = channel.value(processed_dir)
        }

        ch_processing_info = ch_processing_info
            .combine( ch_processed_dir )
            .map { info, _dir ->
                def records = files(info.resolve('**'), type: 'any', hidden: true)
                tuple(info, records.sort())
            }
        ch_processed_directory = ch_processed_directory
            .combine( ch_processed_dir )
            .map { outdir, _dir -> outdir }

        PACKAGE_PROCESSING_INFO(ch_processing_info)
        GENERATE_MD5SUMS(
            ch_processed_directory
                .combine(channel.of('raw', 'processed'))
                .combine(PACKAGE_PROCESSING_INFO.out.zip)
        )
        ch_raw_md5 = GENERATE_MD5SUMS.out.md5sum.filter { f -> f.name.startsWith('raw_') }
        ch_processed_md5 = GENERATE_MD5SUMS.out.md5sum.filter { f -> f.name.startsWith('processed_') }
        VALIDATE_PROCESSING(
            ch_processed_directory,
            PACKAGE_PROCESSING_INFO.out.zip,
            ch_raw_md5,
            ch_processed_md5
        )

        ch_root = Channel.value(results_dir)
        ch_published = pub(PACKAGE_PROCESSING_INFO.out.zip, ch_root, 'GeneLab')
            .mix(pub(GENERATE_MD5SUMS.out.md5sum, ch_root, 'GeneLab'))
            .mix(pub(VALIDATE_PROCESSING.out.validation_log, ch_root, 'GeneLab'))

    emit:
        published = ch_published
}
