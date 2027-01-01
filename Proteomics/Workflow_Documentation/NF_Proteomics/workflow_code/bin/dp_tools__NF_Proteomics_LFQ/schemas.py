import pandera.pandas as pa

runsheet = pa.DataFrameSchema(
    {
        "organism": pa.Column(str, pa.Check.str_length(min_value=1)),
        "data_file": pa.Column(str, pa.Check.str_length(min_value=1)),
        "data_type": pa.Column(str, pa.Check.isin(["DDA", "DIA"]), required=False),
    },
    index=pa.Index(str, pa.Check.str_length(min_value=1), name="Sample Name"),
)
