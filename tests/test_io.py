import gzip

import pandas as pd

from adbm.io import parse_series_matrix


def test_parse_series_matrix_synthetic(tmp_path):
    path = tmp_path / "GSE99999_series_matrix.txt.gz"
    text = "\n".join(
        [
            '!Series_title\t"Synthetic series"',
            '!Series_platform_id\t"GPL00000"',
            "!Sample_geo_accession\tGSM1\tGSM2\tGSM3",
            '!Sample_title\t"a"\t"b"\t"c"',
            '!Sample_characteristics_ch1\t"status: AD"\t"status: CTL"\t"status: MCI"',
            '!Sample_characteristics_ch1\t"age: 70"\t"age: 71"\t"age: 72"',
            "!series_matrix_table_begin",
            "ID_REF\tGSM1\tGSM2\tGSM3",
            "ILMN_1\t10.0\t10.5\t10.2",
            "ILMN_2\t7.0\t7.5\t7.2",
            "!series_matrix_table_end",
        ]
    )
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text)

    expression, metadata, info = parse_series_matrix(path)

    assert expression.shape == (2, 3)
    assert list(expression.columns) == ["GSM1", "GSM2", "GSM3"]
    assert list(metadata.index) == ["GSM1", "GSM2", "GSM3"]
    assert metadata.loc["GSM1", "status"] == "AD"
    assert metadata.loc["GSM2", "age"] == "71"
    assert info["!Series_platform_id"] == "GPL00000"
    assert expression.loc["ILMN_1", "GSM2"] == 10.5
