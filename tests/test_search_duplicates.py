import logging
from datetime import datetime, timedelta
from pathlib import PureWindowsPath
from unittest.mock import patch

import pandas as pd
import pytest

from s1ard.search import STACParquetArchive, _classify_s1_slicing, _filter_s1_duplicates


OLDER = '2020-07-09T01:00:00Z'
NEWER = '2020-07-10T01:00:00Z'
NEWEST = '2020-07-11T01:00:00Z'


def _scene(
    product_id, *, offset=0, sensor='S1A', frame_number='03DDAA', polarization='DV',
    mode='IW', product='GRDH', stop_offset=0, orbit=None,
):
    start = datetime(2020, 7, 8, 18, 26, 43) + timedelta(seconds=offset)
    stop = start + timedelta(seconds=25 + stop_offset)
    if orbit is None:
        orbit = {'S1A': '033367', 'S1B': '022382'}[sensor]
    return (
        f'/catalog/{sensor}_{mode}_{product}_1S{polarization}_'
        f'{start:%Y%m%dT%H%M%S}_{stop:%Y%m%dT%H%M%S}_{orbit}_{frame_number}_{product_id}.SAFE'
    )


def _scene_frame(*rows, slicing_dtype='Int64'):
    frame = pd.DataFrame(
        rows, columns=['scene', 'slice_number', 'total_slices', 'processing_date'],
    )
    names = frame['scene'].map(lambda scene: PureWindowsPath(scene).name)
    frame['sensor'] = names.str[:3]
    frame['frameNumber'] = names.str.split('_').str[-2]
    frame['processing_date'] = pd.to_datetime(frame['processing_date'], utc=True)
    return frame.astype({'slice_number': slicing_dtype, 'total_slices': slicing_dtype})


def test_empty_results():
    result = _filter_s1_duplicates(_scene_frame())

    assert result['scene'].tolist() == []


def test_regular_slices():
    first = _scene('9550')
    second = _scene('9551', offset=23)
    values = _scene_frame((first, 1, 2, OLDER), (second, 2, 2, OLDER))

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second])


@pytest.mark.parametrize(
    'newest_first', [False, True], ids=['oldest-first', 'newest-first'],
)
def test_duplicate_selection(newest_first):
    original = _scene('9550')
    reprocessed = _scene('304A')
    rows = [(original, 1, 2, OLDER), (reprocessed, 1, 2, NEWER)]
    values = _scene_frame(*(rows[::-1] if newest_first else rows))

    result = _filter_s1_duplicates(values)

    assert result['scene'].tolist() == [reprocessed]


@pytest.mark.parametrize(
    ('sensor', 'frame_number'), [('S1A', '03DDAB'), ('S1B', '03DDAA')],
    ids=['different-datatakes', 'same-datatake-id-different-platforms'],
)
def test_independent_datatakes(sensor, frame_number):
    first_original = _scene('9550')
    first_reprocessed = _scene('304A')
    second_original = _scene('9551', offset=60, sensor=sensor, frame_number=frame_number)
    second_reprocessed = _scene('304B', offset=60, sensor=sensor, frame_number=frame_number)
    values = _scene_frame(
        (first_original, 1, 2, OLDER),
        (second_reprocessed, 1, 2, NEWEST),
        (second_original, 1, 2, OLDER),
        (first_reprocessed, 1, 2, NEWER),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first_reprocessed, second_reprocessed])


def test_reset_slice_numbering():
    first = _scene('9550')
    reset = _scene('9551', offset=69)
    values = _scene_frame((first, 1, 3, OLDER), (reset, 1, 4, NEWER))

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, reset])


def test_duplicate_slice_with_shifted_acquisition_times():
    original = _scene('9550')
    reprocessed = _scene('304A', offset=1)
    values = _scene_frame((original, 1, 2, OLDER), (reprocessed, 1, 2, NEWER))

    result = _filter_s1_duplicates(values)

    assert result['scene'].tolist() == [reprocessed]


def test_nrt_only_datatake():
    first = _scene('9550')
    second = _scene('9551', offset=23)
    values = _scene_frame((first, 0, 0, OLDER), (second, 0, 0, NEWER))

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second])


@pytest.mark.parametrize(
    'nrt_date', [OLDER, NEWEST], ids=['nrt-processed-first', 'nrt-processed-last'],
)
def test_nrt_superseded_by_regular_slices(nrt_date):
    nrt = _scene('9550', offset=1)
    first = _scene('304A')
    second = _scene('304B', offset=23)
    values = _scene_frame(
        (nrt, 0, 0, nrt_date), (first, 1, 2, NEWER), (second, 2, 2, NEWER),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second])


@pytest.mark.parametrize(
    'slicing_dtype', ['Int64', 'float64'], ids=['nullable-integers', 'floats-with-nan'],
)
def test_unsliced_acquisitions(slicing_dtype):
    first = _scene('9550')
    second = _scene('9551', offset=23)
    values = _scene_frame(
        (first, None, None, OLDER), (second, None, None, NEWER),
        slicing_dtype=slicing_dtype,
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second])


def test_duplicate_slice_prefers_dominant_configuration():
    original = _scene('9550')
    reprocessed = _scene('304A')
    other_configuration = _scene('304B', polarization='SV')
    second = _scene('9551', offset=23)
    values = _scene_frame(
        (original, 1, 2, OLDER),
        (reprocessed, 1, 2, NEWER),
        (other_configuration, 1, 2, NEWEST),
        (second, 2, 2, OLDER),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([reprocessed, second])


def test_unique_slice_with_different_configuration():
    first = _scene('9550')
    second = _scene('9551', offset=23)
    other_configuration = _scene('9552', offset=46, polarization='SV')
    values = _scene_frame(
        (first, 1, 3, OLDER),
        (second, 2, 3, OLDER),
        (other_configuration, 3, 3, OLDER),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second, other_configuration])


def test_parquet_archive_delegates_duplicate_filtering():
    values = _scene_frame((_scene('9550'), 1, 2, OLDER))
    expected = _scene_frame()
    with patch('s1ard.search._filter_s1_duplicates', return_value=expected) as filter_duplicates:
        result = STACParquetArchive._filter_duplicates(values)

    filter_duplicates.assert_called_once_with(values)
    assert result is expected


def test_filter_preserves_input_and_output_structure():
    original = _scene('9550')
    second = _scene('9551', offset=23)
    reprocessed = _scene('304A')
    third = _scene('9552', offset=46)
    values = _scene_frame(
        (original, 1, 3, OLDER), (second, 2, 3, OLDER),
        (reprocessed, 1, 3, NEWER), (third, 3, 3, OLDER),
    )
    values.insert(0, 'archive_tier', pd.Categorical(['cold', 'hot', 'hot', 'cold']))
    values.index = pd.Index([7, 42, 91, 7], name='catalog_row')
    before = values.copy(deep=True)

    result = _filter_s1_duplicates(values)

    pd.testing.assert_frame_equal(values, before)
    pd.testing.assert_frame_equal(result, before.iloc[[1, 2, 3]])


def test_empty_input_preserves_schema():
    values = _scene_frame(slicing_dtype='float64')
    values['archive_tier'] = pd.Categorical([], categories=['cold', 'hot'])
    values.index = pd.Index([], dtype='int64', name='catalog_row')
    before = values.copy(deep=True)

    result = _filter_s1_duplicates(values)

    pd.testing.assert_frame_equal(values, before)
    pd.testing.assert_frame_equal(result, before)


@pytest.mark.parametrize(
    'column', ['scene', 'sensor', 'frameNumber', 'slice_number', 'total_slices', 'processing_date'],
)
def test_missing_required_column(column):
    values = _scene_frame().drop(columns=column)

    with pytest.raises(ValueError, match=f'Missing required Sentinel-1 columns: {column}'):
        _filter_s1_duplicates(values)


@pytest.mark.parametrize(
    ('number', 'total', 'expected'), [
        (1, 3, 'regular'),
        (3, 3, 'regular'),
        (0, 0, 'nrt'),
        (None, None, 'unsliced'),
        (None, 3, 'unknown'),
        (1, None, 'unknown'),
        (0, 3, 'unknown'),
        (1, 0, 'unknown'),
        (-1, 3, 'unknown'),
        (1, -3, 'unknown'),
        (1.5, 3, 'unknown'),
        (1, 2.5, 'unknown'),
        (4, 3, 'unknown'),
        (float('inf'), 3, 'unknown'),
        (2**53 + 1, float(2**53), 'unknown'),
        ('invalid', None, 'unknown'),
        (False, 0, 'unknown'),
    ],
)
def test_slicing_classification(number, total, expected):
    values = pd.DataFrame(
        {'slice_number': [number], 'total_slices': [total]}, index=[42],
    )

    result = _classify_s1_slicing(values)

    pd.testing.assert_series_equal(result, pd.Series([expected], index=values.index, dtype=object))


@pytest.mark.parametrize('slicing_dtype', ['Int64', 'float64'])
def test_slicing_classification_with_nullable_metadata(slicing_dtype):
    values = pd.DataFrame(
        {'slice_number': [1, 0, None, None, 1, 0], 'total_slices': [2, 0, None, 2, None, None]},
        dtype=slicing_dtype,
    )

    result = _classify_s1_slicing(values)

    assert result.tolist() == ['regular', 'nrt', 'unsliced', 'unknown', 'unknown', 'unknown']


@pytest.mark.parametrize('slicing_dtype', ['Int64', 'float64'])
def test_unknown_slicing_does_not_supersede_nrt(slicing_dtype):
    nrt = _scene('9550')
    partial = _scene('304A', offset=23)
    out_of_range = _scene('304B', offset=46)
    values = _scene_frame(
        (nrt, 0, 0, OLDER), (partial, 0, None, NEWER), (out_of_range, 3, 2, NEWER),
        slicing_dtype=slicing_dtype,
    )
    before = values.copy(deep=True)

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), before)


def test_unknown_slicing_does_not_influence_dominant_configuration():
    original = _scene('9550')
    reprocessed = _scene('304A')
    unknown = [
        _scene(product_id, offset=23 * offset, polarization='SV')
        for offset, product_id in enumerate(['9551', '9552', '9553'], start=1)
    ]
    values = _scene_frame(
        (original, 1, 2, OLDER), (reprocessed, 1, 2, NEWER),
        *((scene, 3, 2, NEWEST) for scene in unknown),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([reprocessed, *unknown])


@pytest.mark.parametrize(
    'dates', [
        [pd.Timestamp('2020-07-10T00:00:00Z'), pd.Timestamp('2020-07-10T01:30:00Z')],
        [pd.Timestamp('2020-07-10T00:00:00'), pd.Timestamp('2020-07-10T01:30:00')],
        [pd.Timestamp('2020-07-10T02:00:00+02:00'), pd.Timestamp('2020-07-09T23:30:00-02:00')],
        ['2020-07-10T02:00:00+02:00', '2020-07-09T23:30:00.000-02:00'],
        [pd.Timestamp('2020-07-10T00:00:00'), '2020-07-09T23:30:00.000-02:00'],
    ],
    ids=['utc-aware', 'naive', 'different-offsets', 'iso-strings', 'mixed'],
)
def test_processing_date_normalization(dates):
    original = _scene('9550')
    reprocessed = _scene('304A')
    values = _scene_frame((original, 1, 2, OLDER), (reprocessed, 1, 2, NEWER))
    values['processing_date'] = dates
    expected = values.iloc[[1]].copy()

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), expected)


def test_missing_processing_dates():
    first = _scene('9550')
    second = _scene('9551', offset=23)
    third = _scene('9552', offset=46)
    values = _scene_frame((first, 1, 3, OLDER), (second, 2, 3, OLDER), (third, 3, 3, OLDER))
    values['processing_date'] = [None, OLDER, pd.NaT]
    before = values.copy(deep=True)

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), before)


@pytest.mark.parametrize('date', ['not-a-date', '', 'today', 123])
def test_invalid_processing_date(date):
    values = _scene_frame((_scene('9550'), 1, 2, OLDER))
    values['processing_date'] = date

    with pytest.raises(ValueError, match='Invalid .*processing_date'):
        _filter_s1_duplicates(values)


@pytest.mark.parametrize(
    'columns', [['sensor'], ['frameNumber'], ['sensor', 'frameNumber']],
    ids=['missing-sensor', 'missing-frame-number', 'missing-both'],
)
def test_missing_datatake_identity(columns):
    original = _scene('9550')
    reprocessed = _scene('304A')
    nrt = _scene('9551', offset=60, frame_number='03DDAB')
    first_missing = _scene('9552', offset=60, frame_number='03DDAB', polarization='SV')
    second_missing = _scene('304B', offset=60, frame_number='03DDAB', polarization='SV')
    missing_nrt = _scene('9553', offset=61, frame_number='03DDAB')
    values = _scene_frame(
        (original, 1, 2, OLDER), (reprocessed, 1, 2, NEWER), (nrt, 0, 0, OLDER),
        (first_missing, 1, 2, OLDER), (second_missing, 1, 2, NEWER),
        (missing_nrt, 0, 0, NEWER),
    )
    values.loc[3:, columns] = None
    # Fallback removes only the older SV acquisition. The missing identity
    # stays missing, and neither of these SV rows can supersede an NRT row.
    expected = values.iloc[[1, 2, 4, 5]].copy()

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), expected)


def test_duplicate_group_without_dominant_configuration():
    first = _scene('9550')
    second = _scene('9551', offset=23)
    third = _scene('9552', offset=46)
    original_sv = _scene('9553', offset=69, polarization='SV')
    reprocessed_sv = _scene('304A', offset=69, polarization='SV')
    values = _scene_frame(
        (first, 1, 4, OLDER), (second, 2, 4, OLDER), (third, 3, 4, OLDER),
        (original_sv, 4, 4, OLDER), (reprocessed_sv, 4, 4, NEWER),
    )

    result = _filter_s1_duplicates(values)

    assert sorted(result['scene']) == sorted([first, second, third, reprocessed_sv])
    keys = ['sensor', 'frameNumber', 'slice_number', 'total_slices']
    assert len(result) == len(values[keys].drop_duplicates())


@pytest.mark.parametrize(
    'include_older', [False, True], ids=['one-valid-date', 'multiple-valid-dates'],
)
def test_duplicate_slice_prefers_valid_processing_dates(include_older):
    missing = _scene('0001')
    newest = _scene('304A')
    rows = [(newest, 1, 2, NEWER), (missing, 1, 2, None)]
    if include_older:
        rows.append((_scene('0002'), 1, 2, OLDER))
    values = _scene_frame(*rows)

    assert _filter_s1_duplicates(values)['scene'].tolist() == [newest]


@pytest.mark.parametrize('processing_date', [OLDER, None], ids=['identical-dates', 'missing-dates'])
@pytest.mark.parametrize('smallest_first', [False, True], ids=['descending', 'ascending'])
def test_duplicate_slice_breaks_date_ties_by_scene_path(processing_date, smallest_first):
    smallest = _scene('304A').replace('/catalog/', '/a/')
    largest = _scene('0001').replace('/catalog/', '/z/')
    scenes = [smallest, largest] if smallest_first else [largest, smallest]
    values = _scene_frame(*((scene, 1, 2, processing_date) for scene in scenes))

    assert _filter_s1_duplicates(values)['scene'].tolist() == [smallest]


def test_identical_scene_and_processing_date_keeps_first_occurrence():
    scene = _scene('9550')
    values = _scene_frame((scene, 1, 2, OLDER), (scene, 1, 2, OLDER))
    values['archive_tier'] = ['cold', 'hot']
    values.index = [91, 42]

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[0]])


@pytest.mark.parametrize('dominant_date', [OLDER, None], ids=['older', 'missing'])
def test_duplicate_slice_prefers_dominant_configuration_before_date(dominant_date):
    dominant = _scene('9550')
    newer_sv = _scene('304A', polarization='SV')
    second = _scene('9551', offset=23)
    values = _scene_frame(
        (dominant, 1, 2, dominant_date), (newer_sv, 1, 2, NEWER),
        (second, 2, 2, OLDER),
    )

    assert sorted(_filter_s1_duplicates(values)['scene']) == sorted([dominant, second])


def test_candidate_ranking_is_independent_for_each_slice_group():
    first = _scene('9550')
    second = _scene('9551', offset=23, polarization='SV')
    third = _scene('9552', offset=46)
    fourth = _scene('9553', offset=69)
    values = _scene_frame(
        (_scene('304A'), 1, 4, None),
        (second, 2, 4, NEWER),
        (_scene('304B', offset=46, polarization='SV'), 3, 4, NEWEST),
        (first, 1, 4, OLDER),
        (_scene('304C', offset=23, polarization='SV'), 2, 4, None),
        (third, 3, 4, None),
        (fourth, 4, 4, OLDER),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 3, 5, 6]])


def test_duplicate_filter_is_idempotent():
    first = _scene('9550')
    second = _scene('9551', offset=23, polarization='SV')
    third = _scene('9552', offset=46, polarization='SV')
    values = _scene_frame(
        (first, 1, 3, NEWEST), (_scene('304A'), 1, 3, NEWER), (_scene('304B'), 1, 3, OLDER),
        (second, 2, 3, OLDER), (third, 3, 3, OLDER),
    )
    values['archive_tier'] = pd.Categorical(['cold', 'hot', 'hot', 'cold', 'cold'])
    values.index = pd.Index([91, 42, 91, 17, 7], name='catalog_row')

    once = _filter_s1_duplicates(values)
    twice = _filter_s1_duplicates(once)

    pd.testing.assert_frame_equal(once, values.iloc[[0, 3, 4]])
    pd.testing.assert_frame_equal(twice, once)


def test_regular_slice_deduplication_logs_at_debug_level(caplog, capsys):
    values = _scene_frame(
        (_scene('9550'), 1, 2, OLDER), (_scene('304A'), 1, 2, NEWER),
    )

    with caplog.at_level(logging.DEBUG, logger='s1ard'):
        _filter_s1_duplicates(values)

    assert capsys.readouterr().out == ''
    assert (
        's1ard', logging.DEBUG, "regularly sliced datatakes affected by duplication: ['S1A_03DDAA']",
    ) in caplog.record_tuples


def test_regular_grd_and_slc_share_slice_identity():
    grd = _scene('9550')
    slc = _scene('9551', product='SLC_')
    values = _scene_frame((grd, 1, 2, OLDER), (slc, 1, 2, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


@pytest.mark.parametrize(
    ('first_options', 'second_options'), [
        ({}, {'product': 'SLC_'}),
        ({}, {'mode': 'EW', 'product': 'GRDM', 'polarization': 'DH'}),
        ({}, {'mode': 'S1', 'product': 'GRDF'}),
        ({'mode': 'S1', 'product': 'GRDF'}, {'mode': 'S2', 'product': 'GRDF'}),
        ({'product': 'SLC_'}, {'mode': 'WV', 'product': 'SLC_', 'polarization': 'SV'}),
    ],
    ids=['grd-and-slc', 'iw-and-ew', 'iw-and-stripmap', 'stripmap-swaths', 'iw-and-wv'],
)
def test_product_families_deduplicate_independently(first_options, second_options):
    first_original = _scene('9550', **first_options)
    first_latest = _scene('304A', **first_options)
    second_original = _scene('9551', **second_options)
    second_latest = _scene('304B', **second_options)
    values = _scene_frame(
        (first_original, 1, 2, OLDER), (second_latest, 1, 2, NEWEST),
        (second_original, 1, 2, OLDER), (first_latest, 1, 2, NEWER),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 3]])


@pytest.mark.parametrize(
    ('regular_options', 'nrt_options'), [
        ({}, {'product': 'SLC_'}),
        ({'product': 'SLC_'}, {}),
        ({}, {'mode': 'EW', 'product': 'GRDM', 'polarization': 'DH'}),
    ],
    ids=['grd-regular-slc-nrt', 'slc-regular-grd-nrt', 'iw-regular-ew-nrt'],
)
def test_regular_slice_keeps_nrt_in_another_family(regular_options, nrt_options):
    regular = _scene('9550', **regular_options)
    nrt = _scene('304A', **nrt_options)
    values = _scene_frame((regular, 1, 2, OLDER), (nrt, 0, 0, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


@pytest.mark.parametrize('nrt_date', [OLDER, NEWEST], ids=['nrt-older', 'nrt-newer'])
def test_regular_slice_supersedes_nrt_of_another_configuration_in_same_family(nrt_date):
    regular = _scene('9550')
    nrt = _scene('304A', product='GRDM', polarization='SV')
    values = _scene_frame((nrt, 0, 0, nrt_date), (regular, 1, 2, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1]])


def test_dominant_configuration_is_selected_within_each_family():
    values = _scene_frame(
        (_scene('9550'), 1, 3, OLDER),
        (_scene('9551', offset=23), 2, 3, OLDER),
        (_scene('9552', offset=46), 3, 3, OLDER),
        (_scene('9553', product='SLC_'), 1, 3, OLDER),
        (_scene('9554', offset=23, product='SLC_'), 2, 3, OLDER),
        (_scene('304A', product='SLC_', polarization='SV'), 1, 3, NEWER),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[:5])


def test_dominant_configuration_uses_distinct_slices():
    first = _scene('9550', polarization='SV')
    second = _scene('9551', offset=23, polarization='SV')
    values = _scene_frame(
        (first, 1, 2, OLDER), (second, 2, 2, OLDER),
        (_scene('304A'), 1, 2, OLDER),
        (_scene('304B'), 1, 2, NEWER),
        (_scene('304C'), 1, 2, NEWEST),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[0, 1]])


def test_dominant_configuration_counts_slices_with_different_totals():
    first = _scene('9550', polarization='SV')
    reset = _scene('9551', offset=46, polarization='SV')
    competing = _scene('304A')
    values = _scene_frame(
        (first, 1, 2, OLDER), (reset, 1, 3, OLDER), (competing, 1, 2, NEWER),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[0, 1]])


@pytest.mark.parametrize('reverse', [False, True], ids=['forward', 'reverse'])
def test_dominant_configuration_breaks_coverage_ties_lexicographically(reverse):
    first = _scene('9550')
    second = _scene('9551', offset=23)
    values = _scene_frame(
        (_scene('304A', polarization='SV'), 1, 2, NEWER),
        (first, 1, 2, OLDER),
        (_scene('304B', offset=23, polarization='SV'), 2, 2, NEWER),
        (second, 2, 2, OLDER),
        (_scene('304C', offset=23, polarization='SV'), 2, 2, NEWEST),
    )
    if reverse:
        values = values.iloc[::-1]

    assert sorted(_filter_s1_duplicates(values)['scene']) == sorted([first, second])


@pytest.mark.parametrize(
    'unknown_scene', [None, pd.NA, float('nan'), '', '/catalog/unrecognized.SAFE'],
    ids=['none', 'pd-na', 'nan', 'empty', 'unrecognized'],
)
def test_missing_or_unrecognized_scene_names_do_not_participate(unknown_scene):
    values = _scene_frame(
        (_scene('9550'), 1, 4, OLDER),
        (_scene('304A', polarization='SV'), 1, 4, NEWEST),
        (_scene('9551', offset=23), 2, 4, OLDER),
        (_scene('9552', offset=46, polarization='SV'), 3, 4, NEWER),
        (_scene('9553', offset=69, polarization='SV'), 4, 4, NEWER),
        (_scene('9554', frame_number='03DDAB'), 1, 2, NEWER),
        (_scene('9555', frame_number='03DDAB'), 0, 0, OLDER),
        (_scene('9556'), 0, 0, OLDER),
    )
    # Keep sensor and datatake metadata populated while replacing the scene names.
    values.loc[3:4, 'scene'] = values.loc[3:4, 'scene'].str.replace(
        '.SAFE', '-malformed.SAFE', regex=False,
    )
    values.loc[[5, 7], 'scene'] = unknown_scene
    before = values.copy(deep=True)

    result = _filter_s1_duplicates(values)

    pd.testing.assert_frame_equal(result, before.iloc[[0, 2, 3, 4, 5, 6, 7]])
    pd.testing.assert_frame_equal(values, before)



def test_reprocessed_unsliced_acquisition_keeps_latest():
    original = _scene('9550')
    reprocessed = _scene('304A')
    distinct = _scene('9551', offset=23)
    values = _scene_frame(
        (original, None, None, OLDER), (distinct, None, None, OLDER),
        (reprocessed, None, None, NEWER),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 2]])


@pytest.mark.parametrize(
    ('number', 'total'), [(None, 2), (1, None), (3, 2), (1.5, 2)],
    ids=['missing-number', 'missing-total', 'out-of-range', 'fractional'],
)
def test_unknown_slicing_falls_back_to_acquisition_time(number, total):
    original = _scene('9550')
    reprocessed = _scene('304A')
    distinct = _scene('9551', offset=1)
    values = _scene_frame(
        (original, number, total, OLDER), (reprocessed, number, total, NEWER),
        (distinct, number, total, OLDER),
        slicing_dtype='float64',
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 2]])


def test_nrt_only_deduplicates_versions_of_same_acquisition():
    original = _scene('9550')
    reprocessed = _scene('304A')
    distinct = _scene('9551', offset=1)
    values = _scene_frame((original, 0, 0, OLDER), (reprocessed, 0, 0, NEWER), (distinct, 0, 0, OLDER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 2]])


@pytest.mark.parametrize(
    'options', [
        {'sensor': 'S1B', 'orbit': '033367'},
        {'mode': 'EW'},
        {'product': 'SLC_'},
        {'product': 'GRDM'},
        {'polarization': 'SV'},
        {'offset': 1, 'stop_offset': -1},
        {'stop_offset': 1},
        {'orbit': '033368'},
        {'frame_number': '03DDAB'},
    ],
    ids=['platform', 'mode', 'product', 'resolution', 'polarization', 'start', 'stop', 'orbit', 'datatake'],
)
def test_fallback_identity_keeps_distinct_acquisitions(options):
    first = _scene('9550')
    second = _scene('304A', **options)
    values = _scene_frame((first, None, None, OLDER), (second, None, None, NEWER))
    # Fallback must use the identifiers in the names even if the table agrees.
    values['sensor'] = 'S1A'
    values['frameNumber'] = '03DDAA'

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


@pytest.mark.parametrize('suffix', ['.SAFE', '.zip', ''], ids=['safe', 'zip', 'bare'])
def test_fallback_identity_ignores_path_and_extension(suffix):
    original = _scene('9550')
    product = PureWindowsPath(_scene('304A')).stem
    reprocessed = str(PureWindowsPath('C:/other/catalog') / f'{product}{suffix}')
    values = _scene_frame((original, None, None, OLDER), (reprocessed, None, None, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1]])


@pytest.mark.parametrize('other_date', [OLDER, None], ids=['older', 'missing'])
def test_fallback_prefers_known_and_recent_processing_dates(other_date):
    older = _scene('0001')
    newest = _scene('9550')
    values = _scene_frame((older, None, None, other_date), (newest, None, None, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1]])


@pytest.mark.parametrize('processing_date', [OLDER, None], ids=['identical-dates', 'missing-dates'])
@pytest.mark.parametrize('reverse', [False, True], ids=['forward', 'reverse'])
def test_fallback_breaks_processing_date_ties_by_scene_path(processing_date, reverse):
    smallest = _scene('9550').replace('/catalog/', '/a/')
    largest = _scene('0001').replace('/catalog/', '/z/')
    values = _scene_frame((smallest, None, None, processing_date), (largest, None, None, processing_date))
    if reverse:
        values = values.iloc[::-1]

    assert _filter_s1_duplicates(values)['scene'].tolist() == [smallest]


def test_fallback_breaks_exact_tie_by_input_position():
    scene = _scene('9550')
    values = _scene_frame((scene, None, None, None), (scene, None, None, None))
    values['archive_tier'] = ['cold', 'hot']
    values.index = [91, 42]

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[0]])


def test_single_retained_regular_slice_supersedes_exact_fallback_duplicates():
    regular_old = _scene('9550')
    regular = _scene('304A')
    unsliced = _scene('304B')
    unknown = _scene('304C')
    values = _scene_frame(
        (regular_old, 1, 2, OLDER), (unsliced, None, None, NEWEST),
        (regular, 1, 2, NEWER), (unknown, 1, None, NEWEST),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[2]])


@pytest.mark.parametrize(
    ('number', 'total'), [(2, 2), (1, 3)], ids=['different-slice-number', 'different-total'],
)
def test_ambiguous_fallback_match_keeps_distinct_regular_slices(number, total):
    first = _scene('9550')
    second = _scene('9551')
    fallback_old = _scene('304A')
    fallback = _scene('304B')
    values = _scene_frame(
        (first, 1, 2, OLDER), (fallback_old, None, None, OLDER),
        (second, number, total, NEWER), (fallback, None, None, NEWEST),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[0, 2, 3]])


def test_regular_slice_does_not_match_fallback_of_another_configuration():
    regular = _scene('9550')
    fallback = _scene('304A', polarization='SV')
    values = _scene_frame((regular, 1, 2, OLDER), (fallback, None, None, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


def test_fallback_does_not_match_discarded_regular_slice():
    discarded = _scene('9550')
    replacement = _scene('304A', offset=1)
    fallback = _scene('304B')
    values = _scene_frame(
        (discarded, 1, 2, OLDER), (replacement, 1, 2, NEWER), (fallback, None, None, NEWEST),
    )

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 2]])


def test_superseded_nrt_does_not_participate_in_fallback_ranking():
    nrt = _scene('9550', polarization='SV')
    fallback = _scene('304A', polarization='SV')
    regular = _scene('304B', offset=23)
    values = _scene_frame((nrt, 0, 0, NEWEST), (fallback, None, None, OLDER), (regular, 1, 2, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values.iloc[[1, 2]])


@pytest.mark.parametrize(
    ('original', 'malformed'), [
        ('20200708T182643', '20200230T182643'),
        ('20200708T182708', '20200708T246708'),
        ('20200708T182708', '20200708T182642'),
    ],
    ids=['invalid-start', 'invalid-stop', 'reversed-interval'],
)
def test_fallback_retains_unreliable_acquisition_times(original, malformed):
    first = _scene('9550').replace(original, malformed)
    second = _scene('304A').replace(original, malformed)
    values = _scene_frame((first, None, None, OLDER), (second, None, None, NEWER))

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


@pytest.mark.parametrize('scene', [None, '/catalog/S1A_IW_GRDH_1SDV_invalid.SAFE'])
def test_fallback_retains_missing_or_unrecognized_scene_names(scene):
    values = _scene_frame(
        (_scene('9550'), None, None, OLDER), (_scene('304A'), None, None, NEWER),
    )
    values['scene'] = scene

    pd.testing.assert_frame_equal(_filter_s1_duplicates(values), values)


def test_fallback_preserves_input_schema_and_is_idempotent():
    values = _scene_frame(
        (_scene('9550'), None, None, OLDER), (_scene('9551', offset=23), 1, 2, OLDER),
        (_scene('304A'), None, None, NEWER), (_scene('304B', offset=23), 1, 2, NEWER),
        (_scene('9552', offset=46), 2, 2, OLDER),
    )
    values.insert(0, 'archive_tier', pd.Categorical(['cold', 'cold', 'hot', 'hot', 'cold']))
    values.index = pd.Index([7, 42, 42, 91, 7], name='catalog_row')
    before = values.copy(deep=True)

    result = _filter_s1_duplicates(values)

    pd.testing.assert_frame_equal(values, before)
    pd.testing.assert_frame_equal(result, before.iloc[[2, 3, 4]])
    pd.testing.assert_frame_equal(_filter_s1_duplicates(result), result)


def test_acquisition_time_fallback_logs_at_debug_level(caplog, capsys):
    values = _scene_frame(
        (_scene('9550'), None, None, OLDER), (_scene('304A'), None, None, NEWER),
    )

    with caplog.at_level(logging.DEBUG, logger='s1ard'):
        _filter_s1_duplicates(values)

    assert capsys.readouterr().out == ''
    assert ('s1ard', logging.DEBUG, 'removed 1 duplicate(s) by acquisition-time fallback') in caplog.record_tuples
