from datetime import datetime, timedelta, timezone
from unittest.mock import ANY, Mock, patch

import pytest
from pystac_client import Client
from pyproj import Transformer
from shapely.geometry import MultiPolygon, box, shape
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
