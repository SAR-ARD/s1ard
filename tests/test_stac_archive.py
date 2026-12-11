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
