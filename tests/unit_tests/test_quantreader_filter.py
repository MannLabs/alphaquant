import pandas as pd

from alphaquant.quant_reader.quantreader_utils import filter_input


def _filter(values, comparator, value):
    df = pd.DataFrame({"col": pd.Series(values, dtype=object)})
    filt = {"f": {"param": "col", "comparator": comparator, "value": value}}
    return list(filter_input(filt, df).index)


def test_equals_true_string_matches_str_and_bool():
    assert _filter(["True", True, "False", False, "Unknown", None], "==", "True") == [0, 1]


def test_not_equals_true_string_keeps_the_rest():
    assert _filter(["True", True, "False", False, "Unknown", None], "!=", "True") == [2, 3, 4, 5]


def test_equals_numeric_zero_matches_int_float_and_str():
    assert _filter([0, 0.0, "0", 1, "1"], "==", 0) == [0, 1, 2]


def test_equals_bool_false_matches_str_and_bool():
    assert _filter(["False", False, True], "==", False) == [0, 1]
