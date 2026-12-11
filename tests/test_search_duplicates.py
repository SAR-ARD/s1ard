import logging
from datetime import datetime, timedelta
from pathlib import PurePosixPath
from unittest.mock import patch

import pandas as pd
import pytest

from s1ard.search import STACParquetArchive, _classify_s1_slicing, _filter_s1_duplicates


OLDER = '2020-07-09T01:00:00Z'
NEWER = '2020-07-10T01:00:00Z'
NEWEST = '2020-07-11T01:00:00Z'


def _scene(product_id, *, offset=0, sensor='S1A', frame_number='03DDAA', polarization='DV'):
    start = datetime(2020, 7, 8, 18, 26, 43) + timedelta(seconds=offset)
    stop = start + timedelta(seconds=25)
    orbit = {'S1A': '033367', 'S1B': '022382'}[sensor]
    return (
        f'/catalog/{sensor}_IW_GRDH_1S{polarization}_'
        f'{start:%Y%m%dT%H%M%S}_{stop:%Y%m%dT%H%M%S}_{orbit}_{frame_number}_{product_id}.SAFE'
    )


def _scene_frame(*rows, slicing_dtype='Int64'):
    frame = pd.DataFrame(
        rows, columns=['scene', 'slice_number', 'total_slices', 'processing_date'],
    )
    names = frame['scene'].map(lambda scene: PurePosixPath(scene).name)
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


@pytest.mark.parametrize('column', ['sensor', 'frameNumber'])
def test_missing_datatake_identity(column):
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
    values.loc[3:, column] = None
    expected = values.iloc[1:].copy()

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
