Scene Search
============

Intro
-----

Scene search is a central component of the s1ard package.
The Level-1 SLC/GRD source scenes and the ARD products are in a many-to-many relationship.
One source scene is covered by multiple ARD products and an individual ARD product will in most cases be covered by two source scenes (see `Figure 1`).

.. figure:: ../_assets/geometry.png
    :width: 100 %
    :align: center
    :alt: Figure 1: geometry comparison.

    Figure 1: Comparison of one central source scene (red), all tiles covering this scene in two different UTM zones (blue, purple), and two neighboring scenes needed for full coverage of all displayed tiles (yellow).

Hence, the processor must ensure that all source scenes relevant for a number of ARD products are processed.
First, all locally available scenes are searched (see `config.ini` search options).
Then, a check is performed to ensure all scenes were actually found by checking the data take ID.
If the processor suspects a missing scene, it will cross-check with the ASF portal whether the scene is indeed missing.
See :func:`s1ard.search.check_acquisition_completeness`.

Just providing a single scene to the processor is possible with the ``scene`` parameter, but this is only supported for ``mode=sar``.
For the ARD modes, multiple scenes are needed and the processor will need to collect them via the defined search method and parameters.

Search configuration with config.ini
------------------------------------

For `Figure 1` we assume the following scene as the central one:

S1A_IW_GRDH_1SDV_20180829T170656_20180829T170721_023464_028DE0_F7BD

The following configuration in the `config.ini` file will select this central scene and its neighbors from the database and create 12 ARD products (as long as no geometry is defined via ``aoi_tiles`` or ``aoi_geometry``).
The search parameters match the acquisition characteristics of the scene.
With ``date_strict`` we ensure that only scenes that were completely acquired in the defined time range are considered (i.e. not any earlier or later).

.. code-block:: INI

    mindate = 20180829T170656
    maxdate = 20180829T170721
    date_strict = True
    sensor = S1A
    acq_mode = IW
    product = GRD
    scene_dir = path/to/scenes
    db_file = scenes.db

Search with cesard.search
-------------------------

In the background the :py:mod:`cesard.search` module is used to do the scene search.
This module contains various tools for searching Sentinel-1 scenes from multiple sources.

For the scene search option above (via ``scene_dir`` and ``db_file``), the function :func:`cesard.search.scene_select` and class :class:`pyroSAR.archive.Archive` are used for finding this scene and its neighbors:

.. code-block:: python

    from cesard.search import scene_select
    from pyroSAR.drivers import Archive
    from spatialist.ancillary import finder

    # SQLite database used for search
    db_file = 'scenes.db'

    # a folder containing Sentinel-1 scenes
    scene_dir = '/path/to/scenes'

    # find the Sentinel-1 scenes in the defined folder
    scenes = finder(target=scene_dir, matchlist=['S1*.zip'])

    # create/open the database file
    with Archive(dbfile=db_file) as archive:
        # insert the found scenes into the database
        archive.insert(scenes)
        # search for scenes and overlapping MGRS tiles matching the defined parameters
        selection, aoi_tiles = scene_select(archive=archive,
                                            sensor='S1A', acquisition_mode='IW',
                                            product='GRD', mindate='20180829T170656',
                                            maxdate='20180829T170721', date_strict=True)
    print('\n'.join(selection))
    print(aoi_tiles)

This will output the three scenes and the 12 tiles displayed above:

.. code-block:: python

    /path/to/scenes/S1A_IW_GRDH_1SDV_20180829T170631_20180829T170656_023464_028DE0_9F36.zip
    /path/to/scenes/S1A_IW_GRDH_1SDV_20180829T170656_20180829T170721_023464_028DE0_F7BD.zip
    /path/to/scenes/S1A_IW_GRDH_1SDV_20180829T170721_20180829T170746_023464_028DE0_5310.zip
    ['32TNR', '32TNS', '32TNT', '32TPR', '32TPS', '32TPT', '32TQR', '32TQS', '32TQT', '33TUL', '33TUM', '33TUN']

STAC API search
---------------

.. note::

    | For full STAC search, the scenes need to exist in the local file system (i.e. not via e.g. HTTPS).
    | The shown examples can only be reproduced on DLR's `terrabyte <https://docs.terrabyte.lrz.de>`_ platform.

Similarly, scene search can be conducted using STAC.
In the `config.ini`, the parameters ``scene_dir`` and ``db_file`` need to be replaced with ``stac_catalog`` and  ``stac_collections``:

.. code-block:: INI

    stac_catalog = https://stac.terrabyte.lrz.de/public/api
    stac_collections = sentinel-1-grd

Internally, the search interface class :class:`s1ard.search.STACArchive` is used instead of :class:`pyroSAR.archive.Archive` as in the example above:

.. code-block:: python

    from s1ard.search import STACArchive

    stac_catalog = 'https://stac.terrabyte.lrz.de/public/api'
    stac_collection = 'sentinel-1-grd'

    with STACArchive(url=stac_catalog, collections=stac_collection) as archive:
        selection, aoi_tiles = scene_select(archive=archive, ...

Basic scene search
------------------

Simple scene search (without selecting neighbors and MGRS tiles) can be done with the `select` methods of the respective driver classes.

pyroSAR
^^^^^^^

See :meth:`pyroSAR.archive.Archive.select`.

.. code-block:: python

    from pyroSAR.drivers import Archive

    db_file = 'scenes.db'
    scene_dir = '/path/to/scenes'

    with Archive(dbfile=db_file) as archive:
        selection = archive.select(sensor='S1A', acquisition_mode='IW',
                                   product='GRD', mindate='20180829T170656',
                                   maxdate='20180829T170721', date_strict=True)
    print('\n'.join(selection))

STAC API
^^^^^^^^

See :meth:`s1ard.search.STACArchive.select`.

.. note::

    | ``maxdate`` is increased by one second because the STAC catalog time stamp is more precise than the defined one and ``2018-08-29T17:07:21Z < 2018-08-29T17:07:21.014592Z``.
    | ``check_exist=False`` is defined to not check the existence of the scene in the local file system.

.. code-block:: python

    from s1ard.search import STACArchive

    stac_catalog = 'https://stac.terrabyte.lrz.de/public/api'
    stac_collection = 'sentinel-1-grd'

    with STACArchive(url=stac_catalog, collections=stac_collection) as archive:
        selection = archive.select(sensor='S1A', acquisition_mode='IW',
                                   product='GRD', mindate='20180829T170656',
                                   maxdate='20180829T170722', date_strict=True,
                                   check_exist=False)
    print('\n'.join(selection))

STAC geoparquet
^^^^^^^^^^^^^^^

See :meth:`s1ard.search.STACParquetArchive.select`.

.. note::

    Parquet columns use STAC property names. Optional deduplication metadata can be missing.

.. code-block:: python

    from s1ard.search import STACParquetArchive

    parquet = '/path/to/*parquet'

    with STACParquetArchive(files=parquet) as archive:
        selection = archive.select(sensor='S1A', acquisition_mode='IW',
                                   product='GRD', mindate='20180829T170656',
                                   maxdate='20180829T170722', date_strict=True)
    print('\n'.join(selection))

ASF
^^^

See :meth:`cesard.search.ASFArchive.select`.

.. code-block:: python

    from cesard.search import ASFArchive

    with ASFArchive() as archive:
        selection = archive.select(sensor='S1A', acquisition_mode='IW',
                                   product='GRD', mindate='20180829T170656',
                                   maxdate='20180829T170722', date_strict=True)
    print('\n'.join(selection))


.. _sentinel-1-scene-deduplication:

Sentinel-1 scene deduplication
------------------------------

:meth:`s1ard.search.STACArchive.select` and :meth:`s1ard.search.STACParquetArchive.select`
use a shared implementation to deduplicate Sentinel-1 scenes by default.
Set ``filter_duplicates=False`` to keep all products matching the search filters.

.. code-block:: python

    from s1ard.search import STACParquetArchive

    with STACParquetArchive(files='/path/to/*.parquet') as archive:
        query = {'sensor': 'S1A', 'product': 'GRD', 'frameNumber': '03DDAA'}
        filtered = archive.select(**query)
        unfiltered = archive.select(**query, filter_duplicates=False)

The archives classify slicing from ``s1:slice_number`` and ``s1:total_slices``.

* **Regular** products have positive integer values with the slice number at
  most the total. Regular duplicates compete within the same datatake, product
  family, slice number and total slice count.
* **Near-real-time (NRT)** products have two zero values. Regular slicing supersedes NRT slicing
  in the same datatake and family regardless of processing date.
* **Unsliced** products have two missing values.
* **Unknown** products have any other combination, including partial or invalid
  slicing metadata.

A family consists of the platform, acquisition mode code or stripmap swath,
and basic product type, such as GRD or SLC. Within each datatake and family, the
configuration covering the most distinct slice number and total count pairs
is preferred. Equal coverage favors the lexicographically smallest full
16-character configuration prefix.

Within the same configuration preference, known processing dates rank newest
first, followed by missing dates. A non-null ``s1:processing_date`` takes
precedence over ``created``. Equal dates are resolved by the lexicographically
smallest scene path and then input position.

After slicing-based deduplication, surviving NRT, unsliced and unknown products,
and products with missing datatake identifiers or missing or unrecognized
platforms, can match by exact acquisition identity. The fallback uses the full configuration, encoded start
and stop times, absolute orbit number and datatake ID from the product name.
A single matching regular slice takes precedence. If multiple retained regular
groups match, all regular slices and the best fallback candidate survive.
Products without recognizable names are kept.

The Parquet archive additionally exposes ``slice_number``, ``total_slices`` and
``processing_date``. The public ``processing_date`` represents the original
``s1:processing_date``, so it can be missing even when ``created`` was used for
ranking. Explicit return fields and query filters still require the corresponding
catalog properties or Parquet columns.

Known limitations
^^^^^^^^^^^^^^^^^

* NRT supersession checks for regular slicing in the same datatake and
  family without evaluating temporal coverage. An archive-wide audit
  confirmed that this can discard acquisition intervals for which no
  regular products are available.

* Regular slice identities are not necessarily unique within a
  datatake and product family. Independent acquisition or processing
  segments can share identical slice numbers and total slice counts.
  The current implementation can incorrectly discard products in
  these cases.

* Configuration dominance uses the slices in the search result,
  which may cover only part of the datatake. Different resolutions
  within the same family can compete. This constitutes configuration
  harmonization rather than deduplication in the strict sense.

* Deduplication decisions depend on the products available in the
  search result. Acquisition coverage preservation is therefore not
  guaranteed for spatially or temporally restricted searches.

* Exact fallback uses the second-resolution timestamps encoded in product
  names. Shifted acquisition intervals cannot match. A match against a
  regular slice uses only surviving regular candidates.

* The catalog creation date is an approximation when the actual product
  processing date is unavailable.

* Backend equivalence applies to metadata that both can represent
  equivalently. The archives have backend-specific return fields, result
  ordering and binary geometry representations.

Archive-wide validation
^^^^^^^^^^^^^^^^^^^^^^^

The shared deduplication implementation was evaluated against a
GeoParquet snapshot containing approximately 3.79 million Sentinel-1
GRD products from all four Sentinel-1 platforms.

The audit compared the implementation against the operational legacy
GeoParquet policy and independently evaluated temporal coverage and
product configuration compatibility.

The results demonstrate several improvements but also identify
limitations requiring further development. Scientific equivalence
in terms of spatial coverage and radiometric properties has not yet
been established.

See the `archive-wide deduplication audit
<https://github.com/SAR-ARD/s1ard/blob/main/docs/development/s1_deduplication_audit.md>`_
for detailed results, reproducible SQL queries and planned improvements.
