from datetime import datetime, timedelta, timezone
from pathlib import Path
from unittest.mock import ANY, Mock, patch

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
