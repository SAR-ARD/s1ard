from unittest.mock import ANY, Mock, patch

import pytest
from pystac_client import Client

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


@pytest.mark.parametrize(('collections', 'expected'), [
    (GRD, [GRD]),
    ([GRD], [GRD]),
    ([GRD, SLC], [GRD, SLC]),
], ids=['string', 'single-element-list', 'multiple-element-list'])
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


@pytest.mark.parametrize(('field', 'value', 'property_name', 'operator', 'expected'), [
    ('sensor', 'S1A', 'platform', '=', 'sentinel-1a'),
    ('sensor', ['S1B', 'S1C', 'S1D'], 'platform', 'in',
     ['sentinel-1b', 'sentinel-1c', 'sentinel-1d']),
    ('product', 'GRD', 'sar:product_type', '=', 'GRD'),
    ('product', ['GRD', 'SLC'], 'sar:product_type', 'in', ['GRD', 'SLC']),
    ('acquisition_mode', 'IW', 'sar:instrument_mode', '=', 'IW'),
    ('acquisition_mode', ['IW', 'EW'], 'sar:instrument_mode', 'in', ['IW', 'EW']),
], ids=['sensor-scalar', 'sensor-list', 'product-scalar', 'product-list',
        'mode-scalar', 'mode-list'])
def test_query_filters(archive, open_catalog, field, value, property_name, operator, expected):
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
    archive.select(sensor='S1A', product='GRD', acquisition_mode='IW', frameNumber='03DDAA')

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
