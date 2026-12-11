import re
from datetime import datetime, timedelta, timezone
from operator import ge, le
import pytest
from pyroSAR.drivers import identify
from pyroSAR.archive import Archive
from s1ard.search import STACArchive, STACParquetArchive, collect_neighbors
from cesard.search import ASFArchive, scene_select
from shapely import wkt
from pyproj import Transformer
from shapely.geometry import box
from shapely.ops import transform
from spatialist.vector import wkt2vector


@pytest.fixture(params=[Archive, ASFArchive, STACArchive, STACParquetArchive])
def archive_setup(request, stac, stac_parquet, tmpdir):
    archive_class = request.param
    search_options = {}
    if archive_class is Archive:
        dbfile = str(tmpdir / 'scenes.db')
        archive_args = {'dbfile': dbfile, 'cleanup': False}
        file_ext = '.zip'
        with ASFArchive() as archive:
            scenes = archive.select(
                sensor='S1A', product='GRD',
                mindate='20200708T170000',
                maxdate='20200708T190000',
                return_value='ASF',
            )
        with Archive(**archive_args) as archive:
            archive.insert(scenes)
    elif archive_class is ASFArchive:
        archive_args = {}
        file_ext = '.zip'
    elif archive_class is STACArchive:
        archive_args = {
            'url': stac['url'],
            'collections': [stac['collection']],
        }
        search_options['check_exist'] = False
        file_ext = '.SAFE'
    elif archive_class is STACParquetArchive:
        archive_args = {'files': stac_parquet}
        file_ext = '.SAFE'
    else:
        raise RuntimeError(
            f'archive_class must be STACArchive or ASFArchive, '
            f'is {type(archive_class)}',
        )
    return archive_class(**archive_args), search_options, file_ext


def test_archive(archive_setup, testdata):
    """Test archive functionality for different archive types."""
    archive, search_options, file_ext = archive_setup
    search_args = {
        'sensor': 'S1A', 'product': 'GRD',
        'mindate': '20200708T182600', 'maxdate': '20200708T182800',
        **search_options,
    }
    
    with archive:
        scenes = archive.select(**search_args)
        assert len(scenes) == 4
        
        # Test neighbor collection
        scene = identify(testdata['s1'])
        neighbors = collect_neighbors(
            archive=archive, scene=scene,
            stac_check_exist=False,
        )
        pids = sorted(
            [re.sub(f'{file_ext}$', '', x)[-4:]
                for x in neighbors],
        )
        assert pids == ['D160', 'DAAD']
        
        return_values = [
            'product', 'acquisition_mode', 'mindate', 'maxdate',
            'sensor', 'frameNumber',
            'geometry_wkt', 'geometry_wkb',
        ]
        values = archive.select(**search_args, return_value=return_values)
        values = [dict(zip(return_values, x)) for x in values]
        
        assert values[0]['product'] == 'GRD'
        assert values[0]['acquisition_mode'] == 'IW'
        assert values[0]['mindate'] == '20200708T182614'
        assert values[0]['maxdate'] == '20200708T182643'
        assert values[0]['sensor'] == 'S1A'
        assert values[0]['frameNumber'] == '03DDAA'
        
        geom = wkt.loads(
            'POLYGON (('
            '-3.54075 4.290702, -1.313489 4.754753, '
            '-1.666533 6.50591, -3.901151 6.046738, '
            '-3.54075 4.290702))',
        )
        assert wkt.loads(values[0]['geometry_wkt']) == geom
        assert values[0]['geometry_wkb'] == geom.wkb
        
        scenes, tiles = scene_select(archive=archive, **search_args)
        
        # four scenes matching the search result:
        # S1A_IW_GRDH_1SDV_20200708T182614_20200708T182643_033367_03DDAA_D160 (first
        # scene of the data take)
        # S1A_IW_GRDH_1SDV_20200708T182643_20200708T182708_033367_03DDAA_9550
        # S1A_IW_GRDH_1SDV_20200708T182708_20200708T182733_033367_03DDAA_DAAD
        # S1A_IW_GRDH_1SDV_20200708T182733_20200708T182758_033367_03DDAA_888C
        
        # 31 MGRS tiles overlapping with the four scenes
        
        # one additional scene to fully cover the MGRS tiles:
        # the default is "date_strict=True" so initially this scene is not selected
        # because it exceeds the defined time range.
        # S1A_IW_GRDH_1SDV_20200708T182758_20200708T182823_033367_03DDAA_A793
        
        assert len(scenes) == 5
        assert len(tiles) == 31


def test_temporal_selection(archive_setup):
    """Verify containment and overlap for the same Sentinel-1 acquisition window."""
    archive, search_options, _ = archive_setup
    query = {
        'sensor': 'S1A', 'product': 'GRD', 'acquisition_mode': 'IW',
        'mindate': '20200708T182640', 'maxdate': '20200708T182715',
        'return_value': ['mindate', 'maxdate'],
        **search_options,
    }
    
    with archive:
        strict = archive.select(**query, date_strict=True)
        overlap = archive.select(**query, date_strict=False)
    
    assert sorted(strict) == [('20200708T182643', '20200708T182708')]
    assert sorted(overlap) == [
        ('20200708T182614', '20200708T182643'),
        ('20200708T182643', '20200708T182708'),
        ('20200708T182708', '20200708T182733'),
    ]


def _assert_scalar_filter(archive_setup, field, nonmatching):
    archive, search_options, _ = archive_setup
    query = {
        'sensor': 'S1A', 'product': 'GRD', 'acquisition_mode': 'IW',
        'mindate': '20200708T182640', 'maxdate': '20200708T182715',
        'date_strict': True, 'return_value': ['mindate', 'maxdate'],
        **search_options,
    }
    
    with archive:
        matching = archive.select(**query)
        excluded = archive.select(**(query | {field: nonmatching}))
    
    assert sorted(matching) == [('20200708T182643', '20200708T182708')]
    assert excluded == []


def test_sensor_filter(archive_setup):
    _assert_scalar_filter(archive_setup, 'sensor', 'S1B')


def test_product_filter(archive_setup):
    archive, search_options, _ = archive_setup
    query = {
        'sensor': 'S1A', 'acquisition_mode': 'IW',
        'mindate': '20200708T182640', 'maxdate': '20200708T182715',
        'date_strict': True, 'return_value': ['product', 'mindate', 'maxdate'],
        **search_options,
    }
    
    with archive:
        grd = archive.select(product='GRD', **query)
        slc = archive.select(product='SLC', **query)
    
    assert sorted(grd) == [('GRD', '20200708T182643', '20200708T182708')]
    expected_slc = (
        [('SLC', '20200708T182641', '20200708T182709')] if isinstance(
            archive, ASFArchive,
        ) else []
    )
    assert sorted(slc) == expected_slc


def test_acquisition_mode_filter(archive_setup):
    _assert_scalar_filter(archive_setup, 'acquisition_mode', 'EW')


def test_aoi_date(archive_setup):
    """Make sure an explicit AOI and date range return the complete selection."""
    archive, search_options, _ = archive_setup
    with archive:
        if isinstance(archive, Archive):
            # Include neighboring slices from the window used by scene_select().
            with ASFArchive() as source:
                scenes = source.select(
                    sensor='S1A', product='GRD',
                    mindate='20200207T051736', maxdate='20200207T052002',
                    date_strict=False, return_value='ASF',
                )
            archive.insert(scenes)
        
        scenes, tiles = scene_select(
            archive=archive,
            sensor='S1A', product='GRD',
            mindate='20200207T051836', maxdate='20200207T051902',
            aoi_tiles=['33TUM'],
            **search_options,
        )
    assert len(scenes) == 2
    assert tiles == ['33TUM']


SPATIAL_QUERY = {
    'sensor': 'S1A', 'product': 'GRD', 'acquisition_mode': 'IW',
    'mindate': '20200708T182640', 'maxdate': '20200708T182715',
    'date_strict': True, 'return_value': ['mindate', 'maxdate'],
}
# The first box lies inside the footprint of the slice ending in 9550.
INSIDE_FOOTPRINT = box(-3, 6.8, -2.99, 6.81)
OUTSIDE_FOOTPRINT = box(10, 45, 10.01, 45.01)
EXPECTED_INTERVAL = [('20200708T182643', '20200708T182708')]


def test_spatial_filter(archive_setup):
    archive, search_options, _ = archive_setup
    with archive:
        with wkt2vector(INSIDE_FOOTPRINT.wkt, srs=4326) as vector:
            matching = archive.select(
                vectorobject=vector,
                **SPATIAL_QUERY,
                **search_options,
            )
        with wkt2vector(OUTSIDE_FOOTPRINT.wkt, srs=4326) as vector:
            excluded = archive.select(
                vectorobject=vector,
                **SPATIAL_QUERY,
                **search_options,
            )
    
    assert sorted(matching) == EXPECTED_INTERVAL
    assert excluded == []


def test_spatial_reprojection(archive_setup):
    archive, search_options, _ = archive_setup
    to_mercator = Transformer.from_crs(4326, 3857, always_xy=True)
    projected = transform(to_mercator.transform, INSIDE_FOOTPRINT)
    
    with archive:
        for polygon, epsg in [(INSIDE_FOOTPRINT, 4326), (projected, 3857)]:
            with wkt2vector(polygon.wkt, srs=epsg) as vector:
                original = vector.convert2wkt()
                result = archive.select(
                    vectorobject=vector,
                    **SPATIAL_QUERY,
                    **search_options,
                )
                
                assert vector.convert2wkt() == original
                assert vector.getProjection('epsg') == epsg
                assert sorted(result) == EXPECTED_INTERVAL


def test_spatial_multiple_features(archive_setup):
    archive, search_options, _ = archive_setup
    features = [INSIDE_FOOTPRINT.wkt, OUTSIDE_FOOTPRINT.wkt]
    with archive, wkt2vector(features, srs=4326) as vector:
        with pytest.raises(RuntimeError, match='one feature'):
            archive.select(vectorobject=vector, **SPATIAL_QUERY, **search_options)


def _select_return_values(archive_setup, return_value, sensor='S1A'):
    archive, search_options, _ = archive_setup
    with archive:
        return archive.select(
            sensor=sensor, product='GRD', acquisition_mode='IW',
            mindate='20200708T182640', maxdate='20200708T182715',
            date_strict=True, return_value=return_value, **search_options,
        )


def test_return_value_order(archive_setup):
    fields = [
        'maxdate',
        'frameNumber',
        'acquisition_mode',
        'sensor',
        'mindate',
        'product',
    ]
    
    assert _select_return_values(archive_setup, fields) == [
        ('20200708T182708', '03DDAA', 'IW', 'S1A', '20200708T182643', 'GRD'),
    ]


@pytest.mark.parametrize(
    'return_value',
    ['product', ['product']],
    ids=['string', 'list'],
)
def test_single_return_value(archive_setup, return_value):
    assert _select_return_values(archive_setup, return_value) == ['GRD']


def test_invalid_return_value(archive_setup):
    with pytest.raises(ValueError):
        _select_return_values(archive_setup, 'unsupported_field')


@pytest.mark.parametrize(
    'return_value', ['product', ['product', 'sensor']], ids=['single', 'multiple'],
)
def test_empty_results(archive_setup, return_value):
    assert _select_return_values(archive_setup, return_value, sensor='S1B') == []


DATATAKE_QUERY = {
    'sensor': 'S1A', 'product': 'GRD', 'acquisition_mode': 'IW',
    'mindate': '20200708T182640', 'maxdate': '20200708T182715',
    'date_strict': True, 'return_value': ['frameNumber', 'mindate', 'maxdate'],
}
EXPECTED_DATATAKE = [('03DDAA', '20200708T182643', '20200708T182708')]


def test_datatake_filter(archive_setup):
    archive, search_options, _ = archive_setup
    query = {**DATATAKE_QUERY, **search_options}
    
    with archive:
        matching = archive.select(frameNumber='03DDAA', **query)
        excluded = archive.select(frameNumber='03DDAB', **query)
    
    assert sorted(matching) == EXPECTED_DATATAKE
    assert excluded == []


@pytest.mark.parametrize(
    'archive_setup', [ASFArchive, STACArchive, STACParquetArchive], indirect=True,
)
def test_datatake_integer(archive_setup):
    archive, search_options, _ = archive_setup
    query = {**DATATAKE_QUERY, **search_options}
    
    with archive:
        hexadecimal = archive.select(frameNumber='03DDAA', **query)
        integer = archive.select(frameNumber=0x03DDAA, **query)
    
    assert sorted(hexadecimal) == EXPECTED_DATATAKE
    assert sorted(integer) == EXPECTED_DATATAKE


@pytest.mark.parametrize(
    ('bound', 'limit', 'date_strict', 'index', 'compare'), [
        ('mindate', '20200708T182640', True, 0, ge),
        ('mindate', '20200708T182640', False, 1, ge),
        ('maxdate', '20200708T182715', True, 1, le),
        ('maxdate', '20200708T182715', False, 0, le),
        ('mindate', '20200708T182644', False, 1, ge),
    ], ids=[
        'strict-lower', 'overlap-lower', 'strict-upper', 'overlap-upper',
        'overlap-lower-excludes-first-slice',
    ],
)
def test_open_temporal_intervals(
    archive_setup,
    bound,
    limit,
    date_strict,
    index,
    compare,
):
    archive, search_options, _ = archive_setup
    query = {
        'sensor': 'S1A', 'product': 'GRD', 'acquisition_mode': 'IW',
        'frameNumber': '03DDAA', 'return_value': ['mindate', 'maxdate'],
        **search_options,
    }
    known_intervals = {
        ('20200708T182614', '20200708T182643'),
        ('20200708T182643', '20200708T182708'),
        ('20200708T182708', '20200708T182733'),
    }
    
    with archive:
        reference = sorted(archive.select(**query))
        assert known_intervals.issubset(reference)
        expected = [interval for interval in reference if
            compare(interval[index], limit)]
        assert expected
        # The first slice ends after 18:26:40. The later overlap bound exercises
        # exclusion.
        if (bound, limit, date_strict) != ('mindate', '20200708T182640', False):
            assert expected != reference
        
        result = archive.select(**query, **{bound: limit}, date_strict=date_strict)
    
    assert sorted(result) == expected


UTC_BOUNDS = (
    datetime(2020, 7, 8, 18, 26, 40, tzinfo=timezone.utc),
    datetime(2020, 7, 8, 18, 27, 15, tzinfo=timezone.utc),
)
UTC_PLUS_TWO_BOUNDS = tuple(
    bound.astimezone(timezone(timedelta(hours=2))) for bound in UTC_BOUNDS
)


@pytest.mark.parametrize(
    'bounds', [
        ('20200708T182640', '20200708T182715'),
        tuple(bound.replace(tzinfo=None) for bound in UTC_BOUNDS),
        UTC_BOUNDS,
        UTC_PLUS_TWO_BOUNDS,
        tuple(bound.isoformat() for bound in UTC_PLUS_TWO_BOUNDS),
    ], ids=['compact', 'naive', 'utc', 'offset-datetime', 'offset-iso8601'],
)
def test_temporal_utc_conversion(archive_setup, bounds):
    archive, search_options, _ = archive_setup
    mindate, maxdate = bounds
    with archive:
        result = archive.select(
            sensor='S1A', product='GRD', acquisition_mode='IW',
            mindate=mindate, maxdate=maxdate, date_strict=True,
            return_value=['mindate', 'maxdate'], **search_options,
        )
    
    assert result == [('20200708T182643', '20200708T182708')]
