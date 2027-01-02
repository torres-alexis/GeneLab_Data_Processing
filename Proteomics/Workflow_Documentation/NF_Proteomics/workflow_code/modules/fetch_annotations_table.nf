process FETCH_ANNOTATIONS_TABLE {
    input:
    val(url)

    output:
    path("annotations.csv"), emit: table

    script:
    def url_arg = "'" + url.replace("'", "'\\''") + "'"
    """
    curl -fgsSL --retry 2 --connect-timeout 15 --max-time 60 -o annotations.csv ${url_arg}
    test -s annotations.csv
    """
}
