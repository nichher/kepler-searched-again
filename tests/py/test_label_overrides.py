import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'tools', 'analysis'))
import label_overrides as lo

OV = [{'kic': '10714072', 'koi': 'K04024.01', 'period_d': '8.40693068', 'new_disposition': 'FALSE POSITIVE'}]


def test_period_match():
    rows, n = lo.apply([{'kic': '10714072', 'period_d': '8.4069', 'disposition': 'CONFIRMED'}], OV)
    assert n == 1 and rows[0]['disposition'] == 'FALSE POSITIVE'


def test_koi_match_and_no_mutation():
    src = [{'kic': '10714072', 'period_d': '99', 'koi': 'K04024.01', 'disposition': 'CONFIRMED'}]
    rows, n = lo.apply(src, OV)
    assert n == 1 and src[0]['disposition'] == 'CONFIRMED'


def test_other_star_or_period_untouched():
    rows, n = lo.apply([{'kic': '10714072', 'period_d': '16.8', 'disposition': 'CONFIRMED'},
                        {'kic': '1', 'period_d': '8.40693068', 'disposition': 'CONFIRMED'},
                        {'kic': 'x', 'period_d': 'nan', 'disposition': 'CONFIRMED'}], OV)
    assert n == 0


def test_shipped_file_loads():
    assert any(r['koi'] == 'K04024.01' for r in lo.load())


def test_different_koi_names_do_not_fall_back_to_period():
    rows, n = lo.apply([{'kic': '10714072', 'period_d': '8.40693068', 'koi': 'K04024.02', 'disposition': 'CONFIRMED'}], OV)
    assert n == 0
