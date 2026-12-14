from datetime import datetime, timedelta, timezone
from pathlib import Path
from unittest.mock import ANY, Mock, patch

import pandas as pd
import pytest
from pystac import Asset, Item
from pystac_client import Client
from pyproj import Transformer
from shapely import wkb, wkt
from shapely.geometry import MultiPolygon, box, mapping, shape
from shapely.ops import transform
from spatialist.vector import wkt2vector

from s1ard.search import STACArchive

URL = 'https://stac.terrabyte.lrz.de/public/api/'
GRD = 'sentinel-1-grd'
SLC = 'sentinel-1-slc'
DEDUPLICATION_COLUMNS = ['scene', 'sensor', 'frameNumber', 'slice_number', 'total_slices', 'processing_date']
OLDER = '2020-07-08T01:00:00Z'
NEWER = '2020-07-10T01:00:00Z'


@pytest.fixture
def open_catalog():
    with patch.object(Client, 'open', return_value=Mock(spec=Client)) as mock_open:
        yield mock_open


def test_url_initialization(open_catalog):
    STACArchive(url=URL, collections=GRD, timeout=15)
    
    open_catalog.assert_called_once_with(url=URL, timeout=15, stac_io=ANY)


@pytest.mark.parametrize(
    ('collections', 'expected'), [
        (GRD, [GRD]),
        ([GRD], [GRD]),
        ([GRD, SLC], [GRD, SLC]),
    ], ids=['string', 'single-element-list', 'multiple-element-list'],
)
def test_collections(open_catalog, collections, expected):
    archive = STACArchive(url=URL, collections=collections)
    
    assert archive.collections == expected


def test_client_initialization(open_catalog):
    client = Mock(spec=Client)
    client.get_self_href.return_value = URL
    
    archive = STACArchive(catalog=client, collections=GRD)
    
    assert archive.catalog is client
    open_catalog.assert_not_called()


@pytest.mark.parametrize('use_both', [False, True], ids=['neither', 'both'])
def test_invalid_initialization(open_catalog, use_both):
    kwargs = {'url': URL, 'catalog': Mock(spec=Client)} if use_both else {}
    
    with pytest.raises(ValueError):
        STACArchive(collections=GRD, **kwargs)


@pytest.fixture
def archive(open_catalog):
    open_catalog.return_value.search.return_value.items.return_value = iter(())
    return STACArchive(url=URL, collections=GRD)


@pytest.mark.parametrize(
    ('field', 'value', 'property_name', 'operator', 'expected'), [
        ('sensor', 'S1A', 'platform', '=', 'sentinel-1a'),
        (
                'sensor', ['S1B', 'S1C', 'S1D'], 'platform', 'in',
                ['sentinel-1b', 'sentinel-1c', 'sentinel-1d'],
        ),
        ('product', 'GRD', 'sar:product_type', '=', 'GRD'),
        ('product', ['GRD', 'SLC'], 'sar:product_type', 'in', ['GRD', 'SLC']),
        ('acquisition_mode', 'IW', 'sar:instrument_mode', '=', 'IW'),
        ('acquisition_mode', ['IW', 'EW'], 'sar:instrument_mode', 'in', ['IW', 'EW']),
    ], ids=[
        'sensor-scalar', 'sensor-list', 'product-scalar', 'product-list',
        'mode-scalar', 'mode-list',
    ],
)
def test_query_filters(
    archive,
    open_catalog,
    field,
    value,
    property_name,
    operator,
    expected,
):
    archive.select(**{field: value})
    
    assert open_catalog.return_value.search.call_args.kwargs['filter'] == {
        'op': 'and',
        'args': [{'op': operator, 'args': [{'property': property_name}, expected]}],
    }


@pytest.mark.parametrize('datatake', ['03DDAA', 0x03DDAA], ids=['hex', 'integer'])
def test_datatake_filter(archive, open_catalog, datatake):
    archive.select(frameNumber=datatake)
    
    assert open_catalog.return_value.search.call_args.kwargs['filter'] == {
        'op': 'and',
        'args': [{'op': '=', 'args': [{'property': 's1:datatake'}, '03DDAA']}],
    }


def test_combined_filters(archive, open_catalog):
    archive.select(
        sensor='S1A',
        product='GRD',
        acquisition_mode='IW',
        frameNumber='03DDAA',
    )
    
    cql = open_catalog.return_value.search.call_args.kwargs['filter']
    assert cql['op'] == 'and'
    assert len(cql['args']) == 4
    for property_name, value in [
        ('platform', 'sentinel-1a'),
        ('sar:product_type', 'GRD'),
        ('sar:instrument_mode', 'IW'),
        ('s1:datatake', '03DDAA'),
    ]:
        assert {'op': '=', 'args': [{'property': property_name}, value]} in cql['args']


@pytest.mark.parametrize(
    ('strict', 'lower_property', 'upper_property'), [
        (True, 'start_datetime', 'end_datetime'),
        (False, 'end_datetime', 'start_datetime'),
    ], ids=['strict', 'overlap'],
)
def test_temporal_filters(
    archive,
    open_catalog,
    strict,
    lower_property,
    upper_property,
):
    archive.select(
        mindate='20200708T182600',
        maxdate='20200708T182800',
        date_strict=strict,
    )
    
    query = open_catalog.return_value.search.call_args.kwargs
    start, end = '2020-07-08T18:26:00Z', '2020-07-08T18:28:00Z'
    assert query['datetime'] == [start, end]
    assert query['filter'] == {
        'op': 'and',
        'args': [
            {'op': '>=', 'args': [{'property': lower_property}, start]},
            {'op': '<=', 'args': [{'property': upper_property}, end]},
        ],
    }


@pytest.mark.parametrize(
    ('strict', 'bound', 'property_name', 'operator'), [
        (True, 'mindate', 'start_datetime', '>='),
        (True, 'maxdate', 'end_datetime', '<='),
        (False, 'mindate', 'end_datetime', '>='),
        (False, 'maxdate', 'start_datetime', '<='),
    ], ids=['strict-lower', 'strict-upper', 'overlap-lower', 'overlap-upper'],
)
def test_open_temporal_intervals(
    archive,
    open_catalog,
    strict,
    bound,
    property_name,
    operator,
):
    date = '2020-07-08T18:26:00Z'
    archive.select(**{bound: date}, date_strict=strict)
    
    query = open_catalog.return_value.search.call_args.kwargs
    assert query['datetime'] == ([date, None] if bound == 'mindate' else [None, date])
    assert query['filter'] == {
        'op': 'and',
        'args': [{'op': operator, 'args': [{'property': property_name}, date]}],
    }


def test_utc_conversion(archive, open_catalog):
    start = datetime(2020, 7, 8, 18, 26, tzinfo=timezone.utc)
    end = datetime(2020, 7, 8, 18, 28, tzinfo=timezone.utc)
    offset = timezone(timedelta(hours=5, minutes=30))
    
    search = open_catalog.return_value.search
    archive.select(mindate=start, maxdate=end)
    utc_query = search.call_args.kwargs
    assert utc_query['datetime'] == ['2020-07-08T18:26:00Z', '2020-07-08T18:28:00Z']
    
    archive.select(mindate=start.replace(tzinfo=None), maxdate=end.replace(tzinfo=None))
    assert search.call_args.kwargs == utc_query
    
    archive.select(mindate=start.astimezone(offset), maxdate=end.astimezone(offset))
    assert search.call_args.kwargs == utc_query


def test_spatial_filter(archive, open_catalog):
    polygon = box(10, 45, 11, 46)
    with wkt2vector(polygon.wkt, srs=4326) as vector:
        archive.select(vectorobject=vector)
    
    intersects = shape(open_catalog.return_value.search.call_args.kwargs['intersects'])
    assert intersects.equals(polygon)


def test_spatial_reprojection(archive, open_catalog):
    polygon = box(10, 45, 11, 46)
    to_mercator = Transformer.from_crs(4326, 3857, always_xy=True)
    projected = transform(to_mercator.transform, polygon)
    with wkt2vector(projected.wkt, srs=3857) as vector:
        original_wkt = vector.convert2wkt()
        archive.select(vectorobject=vector)
        
        assert vector.getProjection('epsg') == 3857
        assert vector.convert2wkt() == original_wkt
    
    intersects = shape(open_catalog.return_value.search.call_args.kwargs['intersects'])
    assert intersects.geom_type == 'Polygon'
    assert intersects.is_valid
    assert intersects.hausdorff_distance(polygon) < 1e-8


def test_spatial_multipolygon(archive, open_catalog):
    multipolygon = MultiPolygon([box(10, 45, 11, 46), box(12, 45, 13, 46)])
    assert multipolygon.is_valid
    with wkt2vector(multipolygon.wkt, srs=4326) as vector:
        archive.select(vectorobject=vector)
    
    intersects = shape(open_catalog.return_value.search.call_args.kwargs['intersects'])
    assert intersects.is_valid
    assert intersects.equals(multipolygon)


def test_spatial_multiple_features(archive, open_catalog):
    polygons = [box(10, 45, 11, 46), box(12, 45, 13, 46)]
    with wkt2vector([polygon.wkt for polygon in polygons], srs=4326) as vector:
        with pytest.raises(RuntimeError, match='one feature'):
            archive.select(vectorobject=vector)
    
    open_catalog.return_value.search.assert_not_called()


@pytest.fixture
def stac_item(archive, tmp_path):
    scene_id = 'S1A_IW_GRDH_1SDV_20200708T182643_20200708T182708_033367_03DDAA_9550'
    polygon = box(10, 45, 11, 46)
    item = Item(
        id=scene_id,
        collection=GRD,
        geometry=mapping(polygon),
        bbox=list(polygon.bounds),
        datetime=datetime(2020, 7, 8, 18, 26, 43, tzinfo=timezone.utc),
        properties={
            'platform': 'sentinel-1a',
            'start_datetime': '2020-07-08T18:26:43.125Z',
            'end_datetime': '2020-07-08T18:27:08.250Z',
            'created': '2020-07-09T01:00:00Z',
            'sar:product_type': 'GRD',
            'sar:instrument_mode': 'IW',
            'sar:polarizations': ['VV', 'VH'],
            's1:datatake': '03DDAA',
        },
    )
    item.add_asset('folder', Asset(href=(tmp_path / f'{scene_id}.SAFE').as_posix()))
    archive.catalog.search.return_value.items.return_value = [item]
    return item


def test_return_values(archive, stac_item):
    fields = [
        'sensor', 'maxdate', 'scene', 'frameNumber', 'acquisition_mode',
        'mindate', 'product', 'geometry_wkt', 'geometry_wkb',
    ]
    [row] = archive.select(return_value=fields, check_exist=False)
    
    assert isinstance(row, tuple)
    assert row[:7] == (
        'S1A', '20200708T182708', stac_item.assets['folder'].href,
        '03DDAA', 'IW', '20200708T182643', 'GRD',
    )
    assert tuple(type(value) for value in row) == (str,) * 8 + (bytes,)


def test_return_geometry(archive, stac_item):
    [(text, binary)] = archive.select(
        return_value=['geometry_wkt', 'geometry_wkb'], check_exist=False,
    )
    
    expected = shape(stac_item.geometry)
    assert isinstance(text, str)
    assert isinstance(binary, bytes)
    assert wkt.loads(text).equals(expected)
    assert wkb.loads(binary).equals(expected)


@pytest.mark.parametrize(
    'return_value',
    ['product', ['product']],
    ids=['string', 'list'],
)
def test_single_return_value(archive, stac_item, return_value):
    assert archive.select(return_value=return_value, check_exist=False) == ['GRD']


def test_invalid_return_value(archive, stac_item):
    with pytest.raises(ValueError, match='unsupported_field'):
        archive.select(return_value='unsupported_field', check_exist=False)


@pytest.mark.parametrize(
    'return_value', ['product', ['product', 'sensor']],
    ids=['single', 'multiple'],
)
def test_empty_results(archive, return_value):
    assert archive.select(return_value=return_value, check_exist=False) == []


@pytest.mark.parametrize('nested', [False, True], ids=['safe-directory', 'nested-file'])
def test_scene_path_extraction(archive, stac_item, nested):
    asset = stac_item.assets['folder']
    scene = Path(asset.href)
    if nested:
        asset.href = (scene / 'measurement' / 'image.tiff').as_posix()
    
    [result] = archive.select(check_exist=False)
    assert Path(result) == scene


def test_scene_path_file_uri(archive, stac_item):
    asset = stac_item.assets['folder']
    local_path = Path(asset.href)
    # Use a POSIX-style asset URI like those published by the catalog.
    scene = '/' + local_path.relative_to(local_path.anchor).as_posix()
    asset.href = f'file://{scene}'
    
    assert archive.select(check_exist=False) == [scene]


@pytest.mark.parametrize('exists', [True, False], ids=['existing', 'missing'])
@pytest.mark.parametrize('check_exist', [True, False], ids=['check', 'no-check'])
def test_scene_existence(archive, stac_item, tmp_path, exists, check_exist):
    asset = stac_item.assets['folder']
    scene = Path(asset.href)
    if exists:
        scene.mkdir()
        subdirectory = tmp_path / 'subdirectory'
        subdirectory.mkdir()
        asset.href = (subdirectory / '..' / scene.name).as_posix()
    elif check_exist:
        with pytest.raises(RuntimeError, match='scene does not exist locally'):
            archive.select(check_exist=True)
        return
    
    [result] = archive.select(check_exist=check_exist)
    assert Path(result) == (scene.resolve() if exists else scene)


@pytest.fixture
def make_stac_item(stac_item):
    def make_item(scene_id, **properties):
        item = stac_item.clone()
        item.id = scene_id
        item.properties.update(properties)
        if 'start_datetime' in properties:
            item.datetime = datetime.fromisoformat(
                properties['start_datetime'].replace('Z', '+00:00'),
            )
        asset = item.assets['folder']
        asset.href = Path(asset.href).with_name(f'{scene_id}.SAFE').as_posix()
        return item
    
    return make_item


@pytest.mark.parametrize(
    'newest_first',
    [False, True],
    ids=['oldest-first', 'newest-first'],
)
def test_duplicate_selection(archive, stac_item, make_stac_item, newest_first):
    newer = make_stac_item(stac_item.id[:-4] + '0001', created='2020-07-10T01:00:00Z')
    items = [newer, stac_item] if newest_first else [stac_item, newer]
    archive.catalog.search.return_value.items.return_value = items
    
    assert archive.select(check_exist=False) == [newer.assets['folder'].href]


def test_multiple_duplicate_groups(archive, stac_item, make_stac_item):
    first_latest = make_stac_item(
        stac_item.id[:-4] + '0001',
        created='2020-07-10T01:00:00Z',
    )
    second_id = stac_item.id.replace(
        '20200708T182643_20200708T182708',
        '20200708T182708_20200708T182733',
    )
    interval = {
        'start_datetime': '2020-07-08T18:27:08Z',
        'end_datetime': '2020-07-08T18:27:33Z',
    }
    second_older = make_stac_item(second_id, **interval)
    second_latest = make_stac_item(
        second_id[:-4] + 'FFFF', **interval,
        created='2020-07-10T01:00:00Z',
    )
    archive.catalog.search.return_value.items.return_value = [
        second_latest, stac_item, second_older, first_latest,
    ]
    
    expected = [item.assets['folder'].href for item in (first_latest, second_latest)]
    assert sorted(archive.select(check_exist=False)) == sorted(expected)


@pytest.mark.parametrize(
    ('original', 'replacement', 'properties'), [
        ('S1A_', 'S1B_', {'platform': 'sentinel-1b'}),
        ('_IW_', '_EW_', {'sar:instrument_mode': 'EW'}),
        ('_GRDH_', '_SLC__', {'sar:product_type': 'SLC'}),
        ('_1SDV_', '_1SSV_', {'sar:polarizations': ['VV']}),
        (
                '20200708T182643',
                '20200708T182644',
                {'start_datetime': '2020-07-08T18:26:44.125Z'},
        ),
        (
                '20200708T182708',
                '20200708T182709',
                {'end_datetime': '2020-07-08T18:27:09.250Z'},
        ),
    ], ids=['platform', 'mode', 'product', 'polarization', 'start', 'stop'],
)
def test_distinct_acquisitions(
    archive, stac_item, make_stac_item, original, replacement,
    properties,
):
    other = make_stac_item(stac_item.id.replace(original, replacement, 1), **properties)
    archive.catalog.search.return_value.items.return_value = [other, stac_item]
    
    expected = [item.assets['folder'].href for item in (stac_item, other)]
    assert sorted(archive.select(check_exist=False)) == sorted(expected)


def test_shared_deduplication_selects_public_rows_by_position(archive, stac_item, make_stac_item):
    custom_date = '2020-07-08T15:00:00-03:00'
    stac_item.properties.update({
        's1:slice_number': '1', 's1:total_slices': 2.5, 's1:processing_date': custom_date,
    })
    other = make_stac_item(stac_item.id[:-4] + '0001', **{
        'platform': 'sentinel-1b', 's1:datatake': '03DDAB',
        's1:slice_number': True, 's1:total_slices': 2,
        's1:processing_date': None, 'created': NEWER, 'sar:instrument_mode': 'EW',
    })
    archive.catalog.search.return_value.items.return_value = [stac_item, other]
    expected_metadata = pd.DataFrame([
        (stac_item.assets['folder'].href, 'S1A', '03DDAA', '1', 2.5, custom_date),
        (other.assets['folder'].href, 'S1B', '03DDAB', True, 2, NEWER),
    ], columns=DEDUPLICATION_COLUMNS, dtype=object)

    with patch('s1ard.search._filter_s1_duplicates', side_effect=lambda values: values.iloc[[1]]) as deduplicate:
        result = archive.select(return_value=['acquisition_mode', 'frameNumber'], check_exist=False)

    deduplicate.assert_called_once()
    [metadata] = deduplicate.call_args.args
    pd.testing.assert_frame_equal(metadata, expected_metadata)
    assert metadata.at[1, 'slice_number'] is True
    assert result == [('EW', '03DDAB')]


def test_empty_selection_passes_metadata_schema(archive):
    expected = pd.DataFrame(columns=DEDUPLICATION_COLUMNS, index=pd.RangeIndex(0), dtype=object)
    with patch('s1ard.search._filter_s1_duplicates', side_effect=lambda values: values) as deduplicate:
        assert archive.select(check_exist=False) == []

    deduplicate.assert_called_once()
    [metadata] = deduplicate.call_args.args
    pd.testing.assert_frame_equal(metadata, expected)


@pytest.mark.parametrize('shifted', [False, True], ids=['same-acquisition', 'shifted-acquisition'])
def test_regular_slice_reprocessing(archive, stac_item, make_stac_item, shifted):
    slicing = {'s1:slice_number': 1, 's1:total_slices': 2, 's1:processing_date': OLDER}
    stac_item.properties.update(slicing)
    newer_id = stac_item.id[:-4] + '0001'
    newer_properties = {**slicing, 's1:processing_date': NEWER}
    if shifted:
        newer_id = newer_id.replace('T182643', 'T182644').replace('T182708', 'T182709')
        newer_properties.update({
            'start_datetime': '2020-07-08T18:26:44Z', 'end_datetime': '2020-07-08T18:27:09Z',
        })
    reprocessed = make_stac_item(newer_id, **newer_properties)
    second_id = stac_item.id.replace('20200708T182643_20200708T182708', '20200708T182708_20200708T182733')
    second_slice = make_stac_item(second_id, **{
        **slicing, 's1:slice_number': 2,
        'start_datetime': '2020-07-08T18:27:08Z', 'end_datetime': '2020-07-08T18:27:33Z',
    })
    archive.catalog.search.return_value.items.return_value = [second_slice, stac_item, reprocessed]

    assert archive.select(check_exist=False) == [
        reprocessed.assets['folder'].href, second_slice.assets['folder'].href,
    ]


def test_regular_slices_with_different_totals_are_independent(archive, stac_item, make_stac_item):
    stac_item.properties.update({'s1:slice_number': 1, 's1:total_slices': 2})
    other = make_stac_item(stac_item.id[:-4] + '0001', **{
        's1:total_slices': 3, 's1:processing_date': NEWER,
    })
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    assert archive.select(check_exist=False) == [other.assets['folder'].href, stac_item.assets['folder'].href]


@pytest.mark.parametrize('nrt_date', [OLDER, NEWER], ids=['nrt-older', 'nrt-newer'])
def test_regular_slices_supersede_nrt_within_family(archive, stac_item, make_stac_item, nrt_date):
    nrt_slicing = {'s1:slice_number': 0, 's1:total_slices': 0, 's1:processing_date': nrt_date}
    nrt = make_stac_item(stac_item.id[:-4] + '0001', **nrt_slicing)
    nrt_slc = make_stac_item(stac_item.id.replace('_GRDH_', '_SLC__'), **{
        **nrt_slicing, 'sar:product_type': 'SLC',
    })
    stac_item.properties.update({
        's1:slice_number': 1, 's1:total_slices': 2, 's1:processing_date': '2020-07-09T01:00:00Z',
    })
    archive.catalog.search.return_value.items.return_value = [nrt, nrt_slc, stac_item]

    assert archive.select(check_exist=False) == [stac_item.assets['folder'].href, nrt_slc.assets['folder'].href]


def test_nrt_versions_use_acquisition_time_fallback(archive, stac_item, make_stac_item):
    stac_item.properties.update({'s1:slice_number': 0, 's1:total_slices': 0, 's1:processing_date': OLDER})
    other = make_stac_item(stac_item.id[:-4] + '0001', **{'s1:processing_date': NEWER})
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]


def test_processing_date_takes_precedence_over_created(archive, stac_item, make_stac_item):
    stac_item.properties.update({'s1:processing_date': OLDER, 'created': NEWER})
    other = make_stac_item(stac_item.id[:-4] + 'FFFF', **{
        's1:processing_date': NEWER, 'created': OLDER,
    })
    archive.catalog.search.return_value.items.return_value = [other, stac_item]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]


@pytest.mark.parametrize('properties', [{}, {'s1:processing_date': None}], ids=['missing', 'null'])
def test_created_used_when_processing_date_is_missing(archive, stac_item, make_stac_item, properties):
    other = make_stac_item(stac_item.id[:-4] + 'FFFF', created=NEWER, **properties)
    stac_item.properties['s1:processing_date'] = OLDER
    archive.catalog.search.return_value.items.return_value = [other, stac_item]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]


def test_missing_processing_date_and_created(archive, stac_item, make_stac_item):
    stac_item.properties.pop('created')
    other = make_stac_item(stac_item.id[:-4] + '0001', **{'s1:processing_date': None, 'created': None})
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]


@pytest.mark.parametrize('date', ['invalid', '', False, 0])
def test_malformed_processing_date_does_not_fall_back_to_created(archive, stac_item, date):
    stac_item.properties['s1:processing_date'] = date

    with pytest.raises(ValueError, match='Invalid processing_date'):
        archive.select(check_exist=False)


@pytest.mark.parametrize(
    'metadata', [
        {},
        {'s1:slice_number': None, 's1:total_slices': None},
        {'s1:slice_number': 1},
        {'s1:total_slices': 2},
    ],
    ids=['absent', 'null', 'missing-total', 'missing-number'],
)
def test_incomplete_slicing_metadata_uses_fallback(archive, stac_item, make_stac_item, metadata):
    stac_item.properties.update(metadata)
    other = make_stac_item(stac_item.id[:-4] + '0001', **{'s1:processing_date': NEWER})
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]


@pytest.mark.parametrize('slice_number', ['1', True, 1.5], ids=['string', 'boolean', 'fractional'])
def test_invalid_slice_numbers_do_not_supersede_nrt(archive, stac_item, make_stac_item, slice_number):
    stac_item.properties.update({'s1:slice_number': slice_number, 's1:total_slices': 2})
    nrt = make_stac_item(stac_item.id.replace('T182643', 'T182644'), **{
        's1:slice_number': 0, 's1:total_slices': 0,
    })
    archive.catalog.search.return_value.items.return_value = [nrt, stac_item]

    assert archive.select(check_exist=False) == [stac_item.assets['folder'].href, nrt.assets['folder'].href]


@pytest.mark.parametrize(
    ('property_name', 'value'), [
        ('s1:datatake', None), ('platform', None), ('platform', 'unrecognized'), ('platform', ['invalid']),
    ],
    ids=['missing-datatake', 'missing-platform', 'unrecognized-platform', 'invalid-platform-type'],
)
def test_incomplete_datatake_identity_uses_fallback(archive, stac_item, make_stac_item, property_name, value):
    stac_item.properties.update({'s1:slice_number': 1, 's1:total_slices': 2})
    other = make_stac_item(stac_item.id[:-4] + '0001', **{
        's1:slice_number': 2, 's1:processing_date': NEWER,
    })
    for item in (stac_item, other):
        if value is None:
            del item.properties[property_name]
        else:
            item.properties[property_name] = value
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    assert archive.select(check_exist=False) == [other.assets['folder'].href]
    if value is None:
        assert all(property_name not in item.properties for item in (stac_item, other))


@pytest.mark.parametrize(
    ('property_name', 'return_value'), [('s1:datatake', 'frameNumber'), ('platform', 'sensor')],
)
def test_missing_requested_public_metadata_is_not_inferred(archive, stac_item, property_name, return_value):
    del stac_item.properties[property_name]

    with pytest.raises(KeyError, match=property_name):
        archive.select(return_value=return_value, check_exist=False)


def test_disabled_deduplication_skips_metadata_validation(archive, open_catalog, stac_item, make_stac_item):
    other = make_stac_item(stac_item.id[:-4] + '0001', **{'s1:processing_date': 'bad-date'})
    other_asset = other.assets['folder']
    other_scene = '/' + Path(other_asset.href).relative_to(Path(other_asset.href).anchor).as_posix()
    other_asset.href = f'file://{other_scene}/measurement/image.tiff'
    stac_item.properties.pop('created')
    archive.catalog.search.return_value.items.return_value = [stac_item, other]

    with patch('s1ard.search._filter_s1_duplicates') as deduplicate:
        result = archive.select(sensor='S1A', check_exist=False, filter_duplicates=False)

    deduplicate.assert_not_called()
    assert result == [other_scene, stac_item.assets['folder'].href]
    assert open_catalog.return_value.search.call_args.kwargs['filter'] == {
        'op': 'and', 'args': [{'op': '=', 'args': [{'property': 'platform'}, 'sentinel-1a']}],
    }


@pytest.mark.parametrize('filter_duplicates', [True, False], ids=['enabled', 'disabled'])
def test_existence_checks_run_before_deduplication(archive, stac_item, make_stac_item, filter_duplicates):
    newer = make_stac_item(stac_item.id[:-4] + '0001', created=NEWER)
    archive.catalog.search.return_value.items.return_value = [newer, stac_item]
    with (
        patch.object(Path, 'exists', side_effect=[True, False]) as exists,
        patch('s1ard.search._filter_s1_duplicates') as deduplicate,
    ):
        with pytest.raises(RuntimeError, match='scene does not exist locally'):
            archive.select(filter_duplicates=filter_duplicates)

    assert exists.call_count == 2
    deduplicate.assert_not_called()


@pytest.mark.parametrize(
    'return_value', [
        'scene', ['scene'], ['frameNumber', 'scene', 'mindate'], ['mindate', 'frameNumber'],
        ['geometry_wkb', 'geometry_wkt'], 'geometry_wkb',
    ],
    ids=['scene', 'scene-list', 'tuple-with-scene', 'metadata-tuple', 'geometry-tuple', 'geometry-scalar'],
)
def test_return_values_come_from_retained_item(archive, stac_item, make_stac_item, return_value):
    retained = make_stac_item(stac_item.id[:-4] + '0001', **{
        'created': NEWER, 's1:datatake': '03DDAB', 'start_datetime': '2020-07-08T18:26:44.125Z',
    })
    polygon = box(30, 45, 31, 46)
    retained.geometry = mapping(polygon)
    archive.catalog.search.return_value.items.return_value = [stac_item, retained]
    expected_fields = {
        'scene': retained.assets['folder'].href, 'frameNumber': '03DDAB', 'mindate': '20200708T182644',
        'geometry_wkb': polygon.wkb, 'geometry_wkt': polygon.wkt,
    }
    fields = [return_value] if isinstance(return_value, str) else return_value
    expected = tuple(expected_fields[field] for field in fields)

    [result] = archive.select(return_value=return_value, check_exist=False)

    if len(fields) == 1:
        assert type(result) is type(expected[0])
        assert result == expected[0]
    else:
        assert isinstance(result, tuple)
        assert tuple(type(value) for value in result) == tuple(type(value) for value in expected)
        assert result == expected


@pytest.mark.parametrize('filter_duplicates', [True, False], ids=['enabled', 'disabled'])
def test_scene_order_by_basename(archive, stac_item, make_stac_item, filter_duplicates):
    first = make_stac_item(stac_item.id[:-4] + '0001')
    first.assets['folder'].href = '/z/' + Path(first.assets['folder'].href).name
    same_basename = make_stac_item(stac_item.id)
    same_basename.assets['folder'].href = '/b/' + Path(same_basename.assets['folder'].href).name
    stac_item.assets['folder'].href = '/a/' + Path(stac_item.assets['folder'].href).name
    items = [first, same_basename, stac_item] if filter_duplicates else [same_basename, stac_item, first]
    archive.catalog.search.return_value.items.return_value = items

    with patch('s1ard.search._filter_s1_duplicates', side_effect=lambda values: values.iloc[::-1]):
        result = archive.select(check_exist=False, filter_duplicates=filter_duplicates)

    assert result == [item.assets['folder'].href for item in (first, same_basename, stac_item)]
