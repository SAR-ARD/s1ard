from datetime import datetime, timedelta
from pathlib import PurePosixPath
from unittest.mock import patch

import pandas as pd
import pytest

from s1ard.search import STACParquetArchive, _filter_s1_duplicates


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
