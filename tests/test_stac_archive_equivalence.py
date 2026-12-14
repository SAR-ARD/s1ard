import json
from datetime import datetime, timedelta, timezone
from unittest.mock import Mock

import duckdb
import pandas as pd
import pytest
from pystac import Asset, Item
from pystac_client import Client
from shapely import wkb, wkt
from shapely.geometry import MultiPolygon, box, mapping, shape
from spatialist.vector import wkt2vector

from s1ard.search import STACArchive, STACParquetArchive


START = datetime(2020, 7, 8, 18, 26, 43, tzinfo=timezone.utc)
OLDER = '2020-07-09T01:00:00Z'
NEWER = '2020-07-10T01:00:00Z'
NEWEST = '2020-07-11T01:00:00Z'
FOOTPRINT = box(10, 45, 11, 46)
PROPERTY_TYPES = {
    'platform': 'string',
    'start_datetime': 'datetime64[ns, UTC]',
    'end_datetime': 'datetime64[ns, UTC]',
    'sar:instrument_mode': 'string',
    'sar:product_type': 'string',
    's1:datatake': 'string',
    's1:slice_number': 'Int64',
    's1:total_slices': 'Int64',
    's1:processing_date': 'string',
    'created': 'string',
}


def _item(
    identifier, *, offset=0, datatake='03DDAA', sensor='S1A', mode='IW',
    product='GRDH', polarization='DV', slicing=(None, None), processing=OLDER,
    created=None, geometry=FOOTPRINT,
):
    start = START + timedelta(seconds=offset)
    stop = start + timedelta(seconds=25)
    scene_id = (
        f'{sensor}_{mode}_{product}_1S{polarization}_'
        f'{start:%Y%m%dT%H%M%S}_{stop:%Y%m%dT%H%M%S}_033367_{datatake}_{identifier}'
    )
    item = Item(
        id=scene_id, geometry=mapping(geometry), bbox=list(geometry.bounds), datetime=start,
        properties={
            'platform': {'S1A': 'sentinel-1a', 'S1B': 'sentinel-1b'}[sensor],
            'start_datetime': start.isoformat(), 'end_datetime': stop.isoformat(),
            'sar:instrument_mode': mode, 'sar:product_type': product[:3],
            's1:datatake': datatake, 's1:slice_number': slicing[0], 's1:total_slices': slicing[1],
            's1:processing_date': processing, 'created': created,
        },
    )
    item.add_asset('folder', Asset(href=f'/synthetic/{scene_id}.SAFE'))
    return item


@pytest.fixture
def make_archives(tmp_path):
    def make(items, *, omit=(), geometry=False, timestamp_columns=()):
        catalog = Mock(spec=Client)
        catalog.get_self_href.return_value = 'https://example.test/stac'
        catalog.search.return_value.items.return_value = items
        stac = STACArchive(catalog=catalog, collections=['sentinel-1-grd', 'sentinel-1-slc'])

        columns = {}
        for key, dtype in PROPERTY_TYPES.items():
            if key not in omit:
                values = [item.properties.get(key) for item in items]
                if key in timestamp_columns or key in ('start_datetime', 'end_datetime'):
                    values = pd.to_datetime(values, utc=True)
                    dtype = 'datetime64[ns, UTC]'
                columns[key] = pd.Series(values, dtype=dtype)
        if 'assets' not in omit:
            columns['assets'] = pd.Series([
                json.dumps({'folder': {'href': f'file://{item.assets["folder"].href}'}}) for item in items
            ], dtype='string')
        if geometry:
            columns['footprint'] = pd.Series([shape(item.geometry).wkb for item in items], dtype=object)

        file = tmp_path / 'catalog.parquet'
        relation = duckdb.from_df(pd.DataFrame(columns))
        if geometry:
            relation = relation.project('* EXCLUDE (footprint), ST_GeomFromWKB(footprint) AS geometry')
        relation.write_parquet(str(file))
        return stac, STACParquetArchive(file.as_posix())

    return make


@pytest.fixture(scope='module', autouse=True)
def spatial_load_error():
    # Initialize the default connection before DuckDB can cache the per-test HOME.
    # LOAD uses the installed extension without downloading it.
    try:
        duckdb.load_extension('spatial')
    except duckdb.Error as exc:
        return str(exc).splitlines()[0]
    return None


@pytest.fixture
def spatial(spatial_load_error):
    if spatial_load_error is not None:
        pytest.skip(f'Local DuckDB spatial extension unavailable: {spatial_load_error}')


def _select_both(archives, **kwargs):
    stac, parquet = archives
    return stac.select(check_exist=False, **kwargs), parquet.select(**kwargs)


def _assert_scenes(archives, items, expected, **kwargs):
    scenes = {item.id[-4:]: item.assets['folder'].href for item in items}
    assert len(scenes) == len(items)
    expected_paths = sorted(scenes[identifier] for identifier in expected)
    for result in _select_both(archives, **kwargs):
        assert sorted(result) == expected_paths


def test_regular_slicing_and_product_families(make_archives):
    items = [
        _item('0001', slicing=(1, 3)),
        _item('0002', offset=1, slicing=(1, 3), processing=NEWER),
        _item('0003', offset=23, slicing=(2, 3)),
        _item('0004', offset=46, slicing=(1, 4)),
        _item('0005', slicing=(1, 3), polarization='SV', processing=NEWEST),
        _item('0006', slicing=(0, 0), processing=NEWEST),
        _item('0007', slicing=(1, 3), product='SLC_'),
        _item('0008', slicing=(1, 3), mode='EW', product='GRDM', polarization='DH'),
    ]
    archives = make_archives(items)

    # No query predicates. The reset slice, SLC and EW products each survive.
    _assert_scenes(archives, items, ['0002', '0003', '0004', '0007', '0008'])
    _assert_scenes(archives, items, ['0001', '0002', '0003', '0004', '0005', '0006', '0007', '0008'],
                   filter_duplicates=False)


def test_acquisition_time_fallback_across_slicing_regimes(make_archives):
    items = [
        _item('0011', slicing=(0, 0)),
        _item('0012', slicing=(0, 0), processing=NEWER),
        _item('0013', offset=23),
        _item('0014', offset=23, processing=NEWER),
        _item('0015', offset=46),
        _item('0016', offset=69, slicing=(1, None)),
        _item('0017', offset=69, slicing=(None, 2), processing=NEWER),
        _item('0018', offset=92, slicing=(1, 2)),
        _item('0019', offset=92, slicing=(2, 2), processing=NEWER),
    ]
    del items[-2].properties['s1:datatake']
    items[-1].properties['s1:datatake'] = None

    _assert_scenes(make_archives(items), items, ['0012', '0014', '0015', '0017', '0019'])


@pytest.mark.parametrize('platform', [None, 'unknown-platform'], ids=['null-platform', 'unknown-platform'])
def test_unrecognized_platform_cannot_supersede_nrt(make_archives, platform):
    items = [
        _item('0021', slicing=(0, 0)),
        _item('0022', slicing=(1, 2), offset=23),
        _item('0023', slicing=(2, 2), offset=23, processing=NEWER),
    ]
    for item in items:
        item.properties['platform'] = platform
    archives = make_archives(items)

    _assert_scenes(archives, items, ['0021', '0023'])
    if platform is not None:
        assert archives[1].select(return_value='sensor') == [platform, platform]


@pytest.mark.parametrize(
    ('first', 'second', 'expected'), [
        ((OLDER, None), (OLDER, None), '0001'),
        ((OLDER, None), ('2020-07-08T22:00:00-03:00', None), '0001'),
        ((OLDER, NEWEST), (NEWER, OLDER), '0002'),
        ((OLDER, None), (None, NEWER), '0002'),
        ((None, None), (None, None), '0001'),
        ((None, None), (OLDER, None), '0002'),
    ],
    ids=['same-date', 'offset-tie', 'processing-over-created', 'null-processing',
         'all-missing', 'known-over-missing'],
)
def test_processing_date_equivalence(make_archives, first, second, expected):
    items = [
        _item('0001', processing=first[0], created=first[1]),
        _item('0002', processing=second[0], created=second[1]),
    ]

    _assert_scenes(make_archives(items), items, [expected])


@pytest.mark.parametrize(
    ('omit', 'expected'), [
        (('s1:slice_number', 's1:total_slices'), '0002'),
        (('s1:processing_date',), '0002'),
        (('s1:processing_date', 'created'), '0001'),
        (('platform', 's1:datatake'), '0002'),
    ],
    ids=['no-slicing', 'created-only', 'no-dates', 'no-platform-or-datatake'],
)
def test_absent_optional_columns(make_archives, omit, expected):
    items = [
        _item('0001', processing=None, created=OLDER),
        _item('0002', processing=None, created=NEWER),
    ]
    for item in items:
        for key in omit:
            del item.properties[key]

    _assert_scenes(make_archives(items, omit=omit), items, [expected])


def test_malformed_processing_date_equivalence(make_archives):
    items = [
        _item('0001', processing='bad-date', created=OLDER),
        _item('0002', processing=NEWER),
    ]
    stac, parquet = make_archives(items)

    with pytest.raises(ValueError, match='Invalid processing_date'):
        stac.select(check_exist=False)
    with pytest.raises(ValueError, match='Invalid processing_date'):
        parquet.select()
    _assert_scenes((stac, parquet), items, ['0001', '0002'], filter_duplicates=False)
    assert _select_both((stac, parquet), return_value='product', filter_duplicates=False) == (
        ['GRD', 'GRD'], ['GRD', 'GRD'],
    )


def test_disabled_deduplication_does_not_require_optional_metadata(make_archives):
    items = [_item('0001'), _item('0002', processing=NEWER)]
    omit = ('platform', 's1:datatake', 's1:slice_number', 's1:total_slices', 's1:processing_date', 'created')
    for item in items:
        for key in omit:
            del item.properties[key]
    archives = make_archives(items, omit=omit)

    _assert_scenes(archives, items, ['0001', '0002'], filter_duplicates=False)
    with pytest.raises(duckdb.BinderException, match='platform'):
        archives[1].select(return_value='sensor', filter_duplicates=False)
    with pytest.raises(duckdb.BinderException, match='s1:datatake'):
        archives[1].select(frameNumber='03DDAA', filter_duplicates=False)


def test_disabled_deduplication_does_not_require_assets_for_metadata_return(make_archives):
    archives = make_archives([_item('0001'), _item('0002')], omit=('assets',))

    assert _select_both(archives, return_value='product', filter_duplicates=False) == (
        ['GRD', 'GRD'], ['GRD', 'GRD'],
    )


@pytest.mark.parametrize(
    'return_value', [
        'scene', ['scene'], ['scene', 'maxdate', 'mindate'], ['mindate', 'sensor', 'maxdate'],
        ['maxdate', 'sensor', 'mindate'],
    ],
    ids=['scalar-scene', 'list-scene', 'tuple-with-scene', 'metadata-tuple', 'reordered-tuple'],
)
def test_public_return_values_from_retained_item(make_archives, return_value):
    old = _item('0001', slicing=(1, 2))
    winner = _item('0002', offset=1, slicing=(1, 2), processing=NEWER)
    fields = {
        'scene': winner.assets['folder'].href, 'mindate': '20200708T182644',
        'maxdate': '20200708T182709', 'sensor': 'S1A',
    }
    names = [return_value] if isinstance(return_value, str) else return_value
    expected = [fields[names[0]]] if len(names) == 1 else [tuple(fields[name] for name in names)]

    assert _select_both(make_archives([winner, old]), return_value=return_value) == (expected, expected)


@pytest.mark.parametrize(
    'timestamp_columns', [('s1:processing_date',), ('created',)],
    ids=['timestamp-processing-date', 'timestamp-created'],
)
def test_public_processing_date_does_not_use_created_fallback(make_archives, timestamp_columns):
    old = _item('0001', slicing=(1, 2))
    winner = _item('0002', slicing=(1, 2), processing=None, created=NEWER)
    distinct = _item('0003', offset=23, slicing=(2, 2), processing=OLDER)
    archives = make_archives([old, winner, distinct], timestamp_columns=timestamp_columns)
    _assert_scenes(archives, [old, winner, distinct], ['0002', '0003'])

    rows = archives[1].select(return_value=['scene', 'processing_date', 'slice_number', 'total_slices'])
    assert len(rows) == 2
    by_scene = {scene: (processing, number, total) for scene, processing, number, total in rows}
    processing, number, total = by_scene[winner.assets['folder'].href]
    assert pd.isna(processing)
    assert (number, total) == (1, 2)
    assert by_scene[distinct.assets['folder'].href] == (pd.Timestamp(OLDER), 2, 2)


@pytest.mark.parametrize('filter_duplicates', [True, False], ids=['enabled', 'disabled'])
@pytest.mark.parametrize('return_value', ['scene', ['scene', 'product']], ids=['single', 'multiple'])
def test_empty_selection(make_archives, return_value, filter_duplicates):
    archives = make_archives([], omit=('s1:processing_date', 'created', 's1:slice_number', 's1:total_slices'))

    assert _select_both(archives, return_value=return_value, filter_duplicates=filter_duplicates) == ([], [])


@pytest.mark.parametrize('return_value', ['geometry_wkt', 'geometry_wkb'])
def test_retained_geometry_equivalence(spatial, make_archives, return_value):
    polygon = box(30, 45, 31, 46)
    items = [_item('0001'), _item('0002', processing=NEWER, geometry=polygon)]
    archives = make_archives(items, geometry=True)

    for [(scene, encoded)] in _select_both(archives, return_value=['scene', return_value]):
        assert scene == items[1].assets['folder'].href
        if return_value == 'geometry_wkb':
            assert isinstance(encoded, (bytes, bytearray))
            decoded = wkb.loads(bytes(encoded))
        else:
            assert isinstance(encoded, str)
            decoded = wkt.loads(encoded)
        assert decoded.equals(polygon)


def test_spatial_search_without_requesting_geometry(spatial, make_archives):
    items = [_item('0001'), _item('0002', offset=23, geometry=box(30, 45, 31, 46))]
    _, parquet = make_archives(items, geometry=True)

    with wkt2vector(box(9, 44, 12, 47).wkt, srs=4326) as extent:
        assert parquet.select(vectorobject=extent, filter_duplicates=False) == [items[0].assets['folder'].href]


def test_antimeridian_filter_retrieves_geometry_when_enabled(spatial, make_archives):
    multi = MultiPolygon([box(178, 45, 180, 46), box(-180, 45, -178, 46)])
    items = [_item('0001'), _item('0002', offset=23, geometry=multi)]
    _, parquet = make_archives(items, geometry=True)

    assert parquet.select(filter_antimeridian=True, filter_duplicates=False) == [items[0].assets['folder'].href]
