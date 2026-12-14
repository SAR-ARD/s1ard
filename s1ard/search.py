from __future__ import annotations

import os
import re
import duckdb
import pandas as pd
from pathlib import Path, PureWindowsPath
from datetime import date, datetime
from dateutil.parser import isoparse, parse as dateparse
from pystac_client import Client
from pystac_client.stac_api_io import StacApiIO
from spatialist.vector import Vector
from shapely.geometry import shape
from pyroSAR.drivers import ID, identify_many
from pyroSAR.archive import SceneArchive
from pyroSAR.patterns import safe as s1_safe_pattern
from cesard.ancillary import date_to_utc, buffer_time
from cesard.search import asf_select

from types import TracebackType
from typing import Any

import logging

log = logging.getLogger('s1ard')


def _classify_s1_slicing(
        values: pd.DataFrame
) -> pd.Series:
    """
    Classify the required `slice_number` and `total_slices` columns per row.

    Integers and integral floats represent the same slicing numbers. Two
    positive integers with slice number at most the total are `regular`.
    Two zeros are `nrt`, two missing values are `unsliced`, and all other
    combinations are `unknown`. Invalid values count as present. The result
    preserves the input index, and classification does not modify the input.
    """
    def is_integer(value: Any) -> bool:
        return pd.api.types.is_integer(value) or (
            pd.api.types.is_float(value) and value.is_integer()
        )

    def classify(number: Any, total: Any, both_missing: bool) -> str:
        if both_missing:
            return 'unsliced'
        if is_integer(number) and is_integer(total):
            if 0 < int(number) <= int(total):
                return 'regular'
            if number == total == 0:
                return 'nrt'
        return 'unknown'

    numbers = values['slice_number']
    totals = values['total_slices']
    both_missing = numbers.isna() & totals.isna()
    return pd.Series(
        (classify(number, total, missing)
         for number, total, missing in zip(numbers, totals, both_missing)),
        index=values.index, dtype=object,
    )


def _s1_product_identity(scene: Any) -> tuple[str | None, ...]:
    """
    Extract the family, configuration, start, stop, orbit and datatake.

    Validate the basename using the SAFE naming pattern. The family uses
    the platform, mode code (swath for stripmap), and basic product type.
    The configuration is the full 16-character prefix. Acquisition fields
    are returned as encoded in the name. Missing or unrecognized names
    have no identity.
    """
    try:
        # Scene paths in a catalog can use either path separator.
        basename = PureWindowsPath(scene).name
    except TypeError:
        return (None,) * 6

    product_id = re.sub(r'\.(?:safe|zip)$', '', basename, flags=re.IGNORECASE)
    match = re.fullmatch(s1_safe_pattern, f'{product_id}.SAFE')
    if match is None:
        return (None,) * 6

    platform, mode, product = match.group('sensor', 'beam', 'product')
    acquisition = match.group('start', 'stop', 'orbitNumber', 'dataTakeID')
    return f'{platform}_{mode}_{product}', product_id[:16], *acquisition


def _filter_s1_duplicates(
        values: pd.DataFrame
) -> pd.DataFrame:
    """
    Filter duplicate Sentinel-1 products without modifying the input.

    The required columns are `scene`, `sensor`, `frameNumber`, `slice_number`,
    `total_slices`, and `processing_date`. An internal copy uses a positional
    index, integer slicing keys, and UTC-aware processing dates. Timestamps
    and ISO-formatted date strings without an offset are interpreted as UTC.
    Missing dates become NaT, and malformed dates raise an error.

    A product family consists of the platform, acquisition mode code, and
    basic product type (for example GRD or SLC) from the scene basename. The
    product configuration is the complete 16-character product prefix.

    Regular slices have positive integer slicing values with slice number
    at most the total. Each regular slice group within a family keeps one
    candidate. For each datatake and family, dominance is based on coverage
    of distinct (slice number, total slices) pairs present in the search
    result, which may represent only part of the datatake. The lexicographically
    smallest configuration wins equal coverage as a deterministic, arbitrary
    tie-breaker.

    Candidates matching the dominant configuration rank first. Within either
    preference, known dates rank before missing dates, and newer dates rank
    before older dates. Ties use the lexicographically smallest scene path,
    then the earliest input position.

    NRT slices have two zeros and are superseded by regular slices of the
    same datatake and family regardless of processing date. Unsliced products
    have two missing slicing values. Unknown products have any other combination.

    After slicing-based deduplication, surviving NRT, unsliced and unknown
    products and products missing sensor or datatake metadata can be deduplicated
    by exact acquisition identity. The fallback keys are the full configuration,
    second-resolution start and stop times, absolute orbit number, and datatake
    identifier encoded in the product name. These fields are used internally.
    Fallback requires valid acquisition timestamps with start at or before stop.

    Fallback ranks known processing dates before missing dates, newest first,
    then the lexicographically smallest scene path and earliest input position.
    A single retained regular slice supersedes all fallback rows of the same
    identity. With no regular match or multiple regular groups, the best
    fallback row survives. The fallback preserves every retained regular slice.

    Missing or unrecognized scene names are retained. Fallback uses exact
    acquisition identities from surviving rows, so shifted acquisitions and
    acquisition times of discarded regular slices cannot match.

    Returns
    -------
    pandas.DataFrame
        Selected original rows in input order, with their index labels,
        column order, dtypes, and any additional columns preserved.
    """
    identity_keys = ["sensor", "frameNumber"]
    datatake_keys = identity_keys + ["_product_family"]
    slicing_keys = ["slice_number", "total_slices"]
    dup_keys = datatake_keys + slicing_keys
    required = ["scene", *identity_keys, *slicing_keys, "processing_date"]
    missing = [column for column in required if column not in values.columns]
    if missing:
        raise ValueError(f"Missing required Sentinel-1 columns: {', '.join(missing)}")

    work = values.loc[:, required].copy()
    work.index = pd.RangeIndex(len(work))

    def parse_date(value: Any) -> pd.Timestamp:
        if isinstance(value, str):
            # Validate the ISO format and let pandas preserve timestamp precision.
            isoparse(value)
        elif not isinstance(value, date) and not pd.api.types.is_datetime64_dtype(type(value)):
            raise ValueError(f"expected a timestamp or ISO-formatted string, got {value!r}")
        return pd.to_datetime(value, utc=True)

    dates = work["processing_date"]
    try:
        if not pd.api.types.is_datetime64_any_dtype(dates.dtype):
            dates = dates.map(parse_date, na_action="ignore")
        work["processing_date"] = pd.to_datetime(dates, utc=True)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid processing_date: {exc}") from exc

    slicing = _classify_s1_slicing(work)
    valid = slicing.isin(["regular", "nrt"])
    for column in slicing_keys:
        work[column] = pd.Series(
            (int(value) if is_valid else value for value, is_valid in zip(work[column], valid)),
            index=work.index, dtype=object,
        )

    acquisition_keys = [
        "_product_configuration", "_acquisition_start", "_acquisition_stop",
        "_absolute_orbit", "_product_datatake",
    ]
    product_columns = ["_product_family", *acquisition_keys]
    work[product_columns] = pd.DataFrame(
        [_s1_product_identity(scene) for scene in work["scene"]],
        index=work.index, columns=product_columns,
    )
    identified = work[datatake_keys].notna().all(axis=1)
    sliced = slicing.eq("regular") & identified
    nrt_sliced = slicing.eq("nrt") & identified

    # Proper slicing supersedes NRT slicing within the same datatake and
    # product family, regardless of processing date.
    # The result is a boolean Series aligned to the full DataFrame index.
    has_proper_slices = (
        work.loc[identified, datatake_keys].assign(_sliced=sliced)
        .groupby(datatake_keys)["_sliced"]
        .transform("any")
        .reindex(work.index, fill_value=False)
    )

    drop_nrt = nrt_sliced & has_proper_slices

    # Count distinct slices per configuration within each datatake and family.
    candidates = work.loc[sliced].copy()
    configuration_key = ["_product_configuration"]
    coverage = (
        candidates.drop_duplicates(dup_keys + configuration_key)
        .groupby(datatake_keys + configuration_key, observed=True, as_index=False)
        .size()
    )
    dominant = (
        coverage.sort_values(["size", "_product_configuration"], ascending=[False, True])
        .drop_duplicates(datatake_keys)
        .set_index(datatake_keys)["_product_configuration"]
        .rename("_dominant_configuration")
    )
    candidates = candidates.join(dominant, on=datatake_keys)
    candidates["_matches_dominant"] = candidates["_product_configuration"].eq(
        candidates["_dominant_configuration"]
    )
    candidates["_scene_path"] = candidates["scene"].astype(str)
    candidates["_position"] = candidates.index

    # Include total_slices in the key because slice numbering can reset within a datatake.
    best_idx = (
        candidates.sort_values(
            ["_matches_dominant", "processing_date", "_scene_path", "_position"],
            ascending=[False, False, True, True],
            na_position="last",
        )
        .groupby(dup_keys)
        .head(1)
        .index
    )
    drop_sliced = sliced & ~work.index.isin(best_idx)
    #######################################################################
    # Summary logging

    # Datatakes affected by obsolete NRT products
    nrt_affected = (
        work.loc[drop_nrt, identity_keys]
        .drop_duplicates()
    )
    nrt_affected = [f"{r.sensor}_{r.frameNumber}"
                    for r in nrt_affected.itertuples(index=False)]
    if len(nrt_affected) > 0:
        log.debug(f'datatakes affected by NRT slicing: {nrt_affected}')

    # Datatakes affected by slice deduplication
    sliced_affected = (
        work.loc[drop_sliced, identity_keys]
        .drop_duplicates()
    )
    sliced_affected = [f"{r.sensor}_{r.frameNumber}"
                       for r in sliced_affected.itertuples(index=False)]
    if len(sliced_affected) > 0:
        log.debug('regularly sliced datatakes affected by duplication: %s', sliced_affected)
    #######################################################################
    to_drop = drop_nrt | drop_sliced

    # Only surviving rows with recognized names can match by acquisition.
    surviving = ~to_drop & work["_product_configuration"].notna()
    if (surviving & ~sliced).any():
        acquisitions = work.loc[surviving]
        start = pd.to_datetime(
            acquisitions["_acquisition_start"], format="%Y%m%dT%H%M%S", errors="coerce",
        )
        stop = pd.to_datetime(
            acquisitions["_acquisition_stop"], format="%Y%m%dT%H%M%S", errors="coerce",
        )
        acquisitions = acquisitions.loc[start.notna() & stop.ge(start)]

        # Each retained regular row represents one distinct regular slice group.
        regular_count = (
            acquisitions.assign(_regular=sliced)
            .groupby(acquisition_keys)["_regular"]
            .transform("sum")
        )
        fallback = acquisitions.loc[~sliced]
        # Exactly one regular match replaces all fallback rows. Multiple
        # matches are ambiguous, so keep the best fallback row in that case.
        ranked = fallback.loc[regular_count.ne(1)].copy()
        ranked["_scene_path"] = ranked["scene"].astype(str)
        ranked["_position"] = ranked.index
        best_fallback = (
            ranked.sort_values(
                ["processing_date", "_scene_path", "_position"],
                ascending=[False, True, True],
                na_position="last",
            )
            .drop_duplicates(acquisition_keys)
            .index
        )
        drop_fallback = fallback.index.difference(best_fallback)
        if len(drop_fallback):
            log.debug("removed %s duplicate(s) by acquisition-time fallback", len(drop_fallback))
            to_drop |= work.index.isin(drop_fallback)

    # Apply the positional mask to the original rows and their full schema.
    log.debug(f"removed {to_drop.sum()} duplicate(s)")
    if to_drop.any():
        return values.iloc[work.index[~to_drop]]
    return values.iloc[:]


class STACArchive(SceneArchive):
    """
    Search for scenes in a SpatioTemporal Asset Catalog.
    Scenes are expected to be unpacked with a folder suffix .SAFE.
    
    Parameters
    ----------
    url:
        the catalog URL. Mutually exclusive with `catalog`.
    collections:
        the catalog collection(s) to be searched
    timeout:
        the allowed timeout in seconds.
        Only applicable when opening a catalog from a URL.
    max_retries:
        the number of times to retry requests.
        Set to `None` to disable retries.
        Only applicable when opening a catalog from a URL.
    catalog:
        an existing STAC API client. This allows the use of
        preconfigured clients, e.g. with custom authentication,
        request modifiers or HTTP settings.
        The client is used without modifying its configuration.
        Mutually exclusive with `url`.
    
    See Also
    --------
    pystac_client.Client
    pystac_client.Client.open
    pystac_client.stac_api_io.StacApiIO
    """
    
    def __init__(
        self,
        url: str | None = None,
        collections: str | list[str] | None = None,
        timeout: int = 60,
        max_retries: int | None = 20,
        *,
        catalog: Client | None = None
    ) -> None:
        if (url is None) == (catalog is None):
            raise ValueError(
                "Exactly one of 'url' and 'catalog' must be provided."
            )
        
        if isinstance(collections, str):
            self.collections = [collections]
        elif isinstance(collections, list):
            self.collections = collections
        else:
            raise TypeError(
                "'collections' must be of type str or list"
            )
        
        if catalog is not None and not isinstance(catalog, Client):
            raise TypeError(
                "'catalog' must be of type pystac_client.Client"
            )
        
        self.timeout = timeout
        self.max_tries = max_retries
        
        if catalog is not None:
            self.catalog = catalog
            self.url = catalog.get_self_href()
        else:
            self.url = url
            self.catalog = self._open_catalog(
                url=url,
                timeout=timeout,
                max_retries=max_retries
            )
    
    def __enter__(self) -> STACArchive:
        return self
    
    def __exit__(
            self,
            exc_type: type[BaseException] | None,
            exc_val: BaseException | None,
            exc_tb: TracebackType | None
    ) -> None:
        self.close()
    
    @staticmethod
    def _open_catalog(
        url: str,
        timeout: int,
        max_retries: int | None
    ) -> Client:
        stac_api_io = StacApiIO(
            max_retries=max_retries
        )
        return Client.open(
            url=url,
            stac_io=stac_api_io,
            timeout=timeout
        )
    
    def close(self) -> None:
        del self.catalog
    
    def select(
            self,
            sensor: str | list[str] | None = None,
            product: str | list[str] | None = None,
            acquisition_mode: str | list[str] | None = None,
            mindate: str | datetime | None = None,
            maxdate: str | datetime | None = None,
            vectorobject: Vector | None = None,
            date_strict: bool = True,
            return_value: str | list[str] = "scene",
            frameNumber: int | str | list[int | str] | None = None,
            check_exist: bool = True,
            filter_duplicates: bool = True,
    ) -> list[str | bytes] | list[tuple[str | bytes]]:
        """
        Select scenes from the catalog. By default, :func:`_filter_s1_duplicates`
        deduplicates Sentinel-1 products using slice metadata with exact
        acquisition-time fallback. The optional `s1:processing_date` property takes
        precedence over `created` when non-null. If both are missing or null,
        the processing date is treated as missing.

        Used STAC property keys:

        - platform
        - start_datetime
        - end_datetime
        - created
        - sar:instrument_mode
        - sar:product_type
        - s1:datatake (custom)
        - s1:slice_number (optional)
        - s1:total_slices (optional)
        - s1:processing_date (optional)

        Parameters
        ----------
        sensor
            S1A | S1B | S1C | S1D
        product
            GRD | SLC
        acquisition_mode
            IW | EW | SM
        mindate
            the minimum acquisition date; timezone-unaware dates are interpreted as UTC.
        maxdate
            the maximum acquisition date; timezone-unaware dates are interpreted as UTC.
        vectorobject
            a geometry with which the scenes need to overlap. The object may only contain one feature.
        date_strict
            treat dates as strict limits or also allow flexible limits to incorporate scenes
            whose acquisition period overlaps with the defined limit?

            - strict: start >= mindate & stop <= maxdate
            - not strict: stop >= mindate & start <= maxdate
        return_value
            the query return value(s). Options:
            
            - acquisition_mode: the sensor's acquisition mode, e.g., IW, EW, SM
            - frameNumber: the frame or datatake number
            - geometry_wkb: the scene's footprint geometry formatted as WKB
            - geometry_wkt: the scene's footprint geometry formatted as WKT
            - mindate: the acquisition start datetime in UTC formatted as YYYYmmddTHHMMSS
            - maxdate: the acquisition end datetime in UTC formatted as YYYYmmddTHHMMSS
            - product: the product type, e.g., SLC, GRD
            - scene: the scene's storage location path (default)
            - sensor: the satellite platform, e.g., S1A or S1B
        frameNumber
            the data take ID in decimal (int) or hexadecimal (str) representation.
            Requires custom STAC key `s1:datatake`.
        check_exist
            check whether found files exist locally?
        filter_duplicates
            filter out reprocessed Sentinel-1 scenes and superseded NRT slices.
            Set to False to return all matching scenes.
        
        Returns
        -------
            If a single return_value is specified: list of values
            If multiple return_values are specified: list of tuples containing the requested values

        See Also
        --------
        pystac_client.Client.search
        """
        pars = locals()
        del pars['date_strict']
        del pars['check_exist']
        del pars['filter_duplicates']
        del pars['return_value']
        del pars['self']
        
        if isinstance(return_value, str):
            return_values = [return_value]
        else:
            return_values = return_value
        
        lookup = {'product': 'sar:product_type',
                  'acquisition_mode': 'sar:instrument_mode',
                  'mindate': 'start_datetime',
                  'maxdate': 'end_datetime',
                  'sensor': 'platform',
                  'frameNumber': 's1:datatake'}
        lookup_platform = {
            'S1A': 'sentinel-1a',
            'S1B': 'sentinel-1b',
            'S1C': 'sentinel-1c',
            'S1D': 'sentinel-1d'
        }
        lookup_platform_reverse = {value: key for key, value
                                   in lookup_platform.items()}
        
        args = {'datetime': [None, None]}
        flt = {'op': 'and', 'args': []}
        for key in pars.keys():
            val = pars[key]
            if val is None:
                continue
            if key in ['mindate', 'maxdate']:
                val = date_to_utc(val, str_format='%Y-%m-%dT%H:%M:%SZ')
            if key == 'mindate':
                args['datetime'][0] = val
                if date_strict:
                    arg = {'op': '>=', 'args': [{'property': 'start_datetime'}, val]}
                else:
                    arg = {'op': '>=', 'args': [{'property': 'end_datetime'}, val]}
                flt['args'].append(arg)
            elif key == 'maxdate':
                args['datetime'][1] = val
                if date_strict:
                    arg = {'op': '<=', 'args': [{'property': 'end_datetime'}, val]}
                else:
                    arg = {'op': '<=', 'args': [{'property': 'start_datetime'}, val]}
                flt['args'].append(arg)
            elif key == 'vectorobject':
                if isinstance(val, Vector):
                    if val.nfeatures > 1:
                        raise RuntimeError("'vectorobject' may only contain one feature")
                    with val.clone() as vec:
                        vec.reproject(4326)
                        feat = vec.getFeatureByIndex(0)
                        json = feat.ExportToJson(as_object=True)['geometry']
                        feat = None
                        args['intersects'] = json
                else:
                    raise TypeError('argument vectorobject must be of type spatialist.vector.Vector')
            else:
                if isinstance(val, (str, int)):
                    val = [val]
                val_format = []
                for v in val:
                    if key == 'sensor':
                        v = lookup_platform[v]
                    if key == 'frameNumber' and isinstance(v, int):
                        v = '{:06X}'.format(v)  # convert to hexadecimal
                    val_format.append(v)
                if len(val_format) == 1:
                    arg = {'op': '=', 'args': [{'property': lookup[key]}, val_format[0]]}
                else:
                    arg = {'op': 'in', 'args': [{'property': lookup[key]}, val_format]}
                flt['args'].append(arg)
        if len(flt['args']) == 0:
            flt = None
        if args['datetime'] == [None, None]:
            args['datetime'] = None
        result = self.catalog.search(collections=self.collections,
                                     filter=flt, max_items=None,
                                     **args)
        result = list(result.items())
        rows = []
        metadata_rows = []
        for item in result:
            assets = item.assets
            ref = assets[list(assets.keys())[0]]
            href = ref.href
            scene = href[:re.search(r'\.SAFE', href).end()]
            scene = re.sub('^file://', '', scene)
            if Path(scene).exists():
                scene = os.path.realpath(scene)
            else:
                if check_exist:
                    raise RuntimeError('scene does not exist locally:', scene)
            
            # prepare return values
            values = []
            for key in return_values:
                if key == "scene":
                    values.append(scene)
                elif key in lookup.keys():
                    value = item.properties[lookup[key]]
                    if key in ['mindate', 'maxdate']:
                        value = dateparse(value).strftime('%Y%m%dT%H%M%S')
                    if key == 'sensor':
                        value = lookup_platform_reverse[value]
                    values.append(value)
                # reverse coordinate order to be consistent with ASF return
                elif key == "geometry_wkt":
                    values.append(shape(item.geometry).wkt)
                elif key == "geometry_wkb":
                    values.append(shape(item.geometry).wkb)
                else:
                    raise ValueError(f"Invalid return value: {key}")
            
            rows.append((scene, values[0] if len(values) == 1 else tuple(values)))
            if filter_duplicates:
                props = item.properties
                platform = props.get("platform")
                sensor_code = lookup_platform_reverse.get(platform) if isinstance(platform, str) else None
                processing_date = props.get("s1:processing_date")
                if processing_date is None:
                    processing_date = props.get("created")
                metadata_rows.append((
                    scene, sensor_code, props.get("s1:datatake"),
                    props.get("s1:slice_number"), props.get("s1:total_slices"), processing_date,
                ))

        if filter_duplicates:
            metadata = pd.DataFrame(
                metadata_rows,
                columns=[
                    "scene", "sensor", "frameNumber", "slice_number", "total_slices", "processing_date",
                ],
                dtype=object,
            )
            metadata = _filter_s1_duplicates(metadata)
            positions = metadata.index
        else:
            positions = range(len(rows))

        # Sort by basename, preserving catalog order for identical basenames.
        order = sorted(positions, key=lambda position: (os.path.basename(rows[position][0]), position))
        return [rows[position][1] for position in order]


class STACParquetArchive(SceneArchive):
    """
    Search for scenes in STAC geoparquet dump.
    Scenes are expected to be unpacked with a folder suffix .SAFE.

    Parameters
    ----------
    files:
        the file search pattern, e.g. `/path/to/*parquet`
    """
    
    def __init__(self, files: str) -> None:
        self.files = files
    
    def __enter__(self) -> STACParquetArchive:
        return self
    
    def __exit__(
            self,
            exc_type: type[BaseException] | None,
            exc_val: BaseException | None,
            exc_tb: TracebackType | None
    ) -> None:
        return
    
    @staticmethod
    def _filter_antimeridian(df: pd.DataFrame) -> pd.DataFrame:
        # The geometry of scenes crossing the antimeridian is stored as multipolygon.
        out = df[df["geometry_wkt"].str.startswith("POLYGON")]
        if len(out) < len(df):
            log.debug(f'removed {len(df) - len(out)} '
                      f'scene(s) crossing the antimeridian')
        return out
    
    @staticmethod
    def _filter_duplicates(
            values: pd.DataFrame
    ) -> pd.DataFrame:
        return _filter_s1_duplicates(values)
    
    def close(self) -> None:
        pass
    
    def select(
            self,
            sensor: str | list[str] | None = None,
            product: str | list[str] | None = None,
            acquisition_mode: str | list[str] | None = None,
            mindate: str | datetime | None = None,
            maxdate: str | datetime | None = None,
            vectorobject: Vector | None = None,
            date_strict: bool = True,
            return_value: str | list[str] = 'scene',
            frameNumber: int | str | list[int | str] | None = None,
            filter_antimeridian: bool = False,
            filter_duplicates: bool = True
    ) -> list[str | bytes] | list[tuple[str | bytes]]:
        """
        Select scenes from a STAC catalog's geoparquet dump.

        :func:`_filter_s1_duplicates` applies slice-based deduplication and exact
        acquisition-time fallback. Missing optional deduplication columns are
        treated as null internally. The effective processing date uses non-null
        `s1:processing_date`, then `created`, then a missing value. The public
        `processing_date` return value always represents `s1:processing_date`.

        Used STAC property keys:

        - platform
        - start_datetime
        - end_datetime
        - sar:instrument_mode
        - sar:product_type
        - s1:datatake (custom)
        - s1:slice_number (custom)
        - s1:total_slices (custom)
        - s1:processing_date (optional for deduplication)
        - created (optional processing-date fallback)

        Parameters
        ----------
        sensor:
            S1A | S1B | S1C | S1D
        product:
            GRD | SLC
        acquisition_mode:
            IW | EW | SM
        mindate:
            the minimum acquisition date; timezone-unaware dates are interpreted as UTC.
        maxdate:
            the maximum acquisition date; timezone-unaware dates are interpreted as UTC.
        vectorobject:
            a geometry with which the scenes need to overlap
        date_strict:
            treat dates as strict limits or also allow flexible limits to incorporate scenes
            whose acquisition period overlaps with the defined limit?

            - strict: start >= mindate & stop <= maxdate
            - not strict: stop >= mindate & start <= maxdate
        return_value:
            the query return value(s). Options:
            
            - acquisition_mode: the sensor's acquisition mode, e.g., IW, EW, SM
            - frameNumber: the frame or datatake number
            - geometry_wkb: the scene's footprint geometry formatted as WKB
            - geometry_wkt: the scene's footprint geometry formatted as WKT
            - mindate: the acquisition start datetime in UTC formatted as YYYYmmddTHHMMSS
            - maxdate: the acquisition end datetime in UTC formatted as YYYYmmddTHHMMSS
            - product: the product type, e.g., SLC, GRD
            - scene: the scene's storage location path (default)
            - sensor: the satellite platform, e.g., S1A or S1B
            - slice_number: the slice number (position) in the datatake
            - total_slices: the number of slices (products) in the datatake
            - processing_date: the original s1:processing_date as a pandas datetime value
        frameNumber:
            the data take ID in decimal (int) or hexadecimal (str) representation.
            Requires custom STAC key `s1:datatake`.
        filter_antimeridian:
            remove scenes crossing the antimeridian
        filter_duplicates:
            filter out reprocessed Sentinel-1 scenes and superseded NRT slices.
            Set to False to return all matching scenes.

        Returns
        -------
            the selected return value(s). Depending on whether a single or multiple
            values have been defined for `return_value`, the returned list will
            contain strings or tuples.
        
        See Also
        --------
        duckdb.query
        """
        pars = locals()
        
        del pars['self']
        del pars['date_strict']
        del pars['return_value']
        del pars['filter_antimeridian']
        del pars['filter_duplicates']
        
        lookup = {
            'product': 'sar:product_type',
            'acquisition_mode': 'sar:instrument_mode',
            'mindate': 'start_datetime',
            'maxdate': 'end_datetime',
            'sensor': 'platform',
            'frameNumber': 's1:datatake',
            'slice_number': 's1:slice_number',
            'total_slices': 's1:total_slices',
            'processing_date': 's1:processing_date'
        }
        lookup_platform = {'S1A': 'sentinel-1a',
                           'S1B': 'sentinel-1b',
                           'S1C': 'sentinel-1c',
                           'S1D': 'sentinel-1d'}
        return_value_mapping = {
            "geometry_wkb": "ST_AsWKB(geometry)",
            "geometry_wkt": "ST_AsText(geometry)",
            "mindate": f"STRFTIME({lookup['mindate']} AT TIME ZONE 'UTC', '%Y%m%dT%H%M%S')",
            "maxdate": f"STRFTIME({lookup['maxdate']} AT TIME ZONE 'UTC', '%Y%m%dT%H%M%S')",
            "scene": "replace(json_extract_string(assets::json, '$.folder.href'), 'file://', '')"
        }
        for k, v in lookup.items():
            if k not in return_value_mapping:
                return_value_mapping[k] = f"\"{lookup[k]}\""
        
        return_values = return_value if isinstance(return_value, list) else [return_value]
        for return_value in return_values:
            if return_value not in return_value_mapping:
                raise ValueError(f"unsupported return value '{return_value}'.\n"
                                 f"supported options: {list(return_value_mapping.keys())}")
        
        terms = []
        for key in pars.keys():
            val = pars[key]
            if val is None:
                continue
            if key in ['mindate', 'maxdate']:
                val = date_to_utc(val, str_format='%Y-%m-%dT%H:%M:%SZ')
            if key == 'mindate':
                if date_strict:
                    terms.append(f'"start_datetime" >= \'{val}\'')
                else:
                    terms.append(f'"end_datetime" >= \'{val}\'')
            elif key == 'maxdate':
                if date_strict:
                    terms.append(f'"end_datetime" <= \'{val}\'')
                else:
                    terms.append(f'"start_datetime" <= \'{val}\'')
            elif key == 'vectorobject':
                if isinstance(val, Vector):
                    if val.nfeatures > 1:
                        raise RuntimeError("'vectorobject' may only contain one feature")
                    with val.clone() as tmp:
                        tmp.reproject(4326)
                        wkt = tmp.convert2wkt(set3D=False)[0]
                    terms.append(f'ST_Intersects(geometry, '
                                 f'ST_GeomFromText(\'{wkt}\'))')
                else:
                    raise TypeError('argument vectorobject must be of type spatialist.vector.Vector')
            else:
                if isinstance(val, (str, int)):
                    val = [val]
                val_format = []
                for v in val:
                    if key == 'sensor':
                        v = lookup_platform[v]
                    if key == 'frameNumber' and isinstance(v, int):
                        v = '{:06X}'.format(v)  # convert to hexadecimal
                    val_format.append(v)
                if len(val_format) == 1:
                    subterm = f'"{lookup[key]}" = \'{val_format[0]}\''
                else:
                    subterm = f'"{lookup[key]}" IN {tuple(val_format)}'
                terms.append(subterm)
        source = f"'{self.files}'"
        projections = {key: return_value_mapping[key] for key in return_values}
        if filter_antimeridian:
            projections["geometry_wkt"] = return_value_mapping["geometry_wkt"]

        if filter_duplicates:
            # DESCRIBE binds the Parquet schema without scanning the rows.
            columns = {row[0].lower() for row in duckdb.query(f"DESCRIBE SELECT * FROM {source}").fetchall()}
            optional_types = {
                "sensor": "VARCHAR", "frameNumber": "VARCHAR",
                "slice_number": "BIGINT", "total_slices": "BIGINT",
                "processing_date": "TIMESTAMP",
            }
            metadata_columns = ["scene", *optional_types]
            projections["scene"] = return_value_mapping["scene"]
            for key, sql_type in optional_types.items():
                if key not in projections:
                    projections[key] = (
                        return_value_mapping[key] if lookup[key].lower() in columns else f"NULL::{sql_type}"
                    )
            projections["_created"] = '"created"' if "created" in columns else "NULL::TIMESTAMP"

        if vectorobject is not None or any(key in projections for key in ("geometry_wkt", "geometry_wkb")):
            try:
                duckdb.load_extension("spatial")
            except duckdb.IOException:
                duckdb.install_extension("spatial")
                duckdb.load_extension("spatial")

        sql_where = ' WHERE ' + ' AND '.join(terms) if terms else ''
        sql_return_value = ', '.join(f'{expression} as {key}' for key, expression in projections.items()) or '1'
        result = duckdb.query(f"SELECT {sql_return_value} FROM {source}{sql_where}").df()
        lookup_platform_rev = {value: key for key, value in lookup_platform.items()}

        if filter_antimeridian:
            result = self._filter_antimeridian(result)

        if filter_duplicates:
            metadata = result[metadata_columns].copy()
            metadata["sensor"] = metadata["sensor"].map(lookup_platform_rev)
            processing_dates = metadata["processing_date"].astype(object)
            metadata["processing_date"] = processing_dates.where(
                processing_dates.notna(), result["_created"].astype(object),
            )
            result = result.loc[self._filter_duplicates(metadata).index]

        if "sensor" in return_values:
            result = result.assign(sensor=result["sensor"].replace(lookup_platform_rev))
        if "processing_date" in return_values:
            result = result.assign(processing_date=pd.to_datetime(result["processing_date"]))

        # reduce the return values to those defined by the user
        result = result[return_values]
        
        # return the result
        if len(return_values) == 1:
            return list(result.iloc[:, 0])
        else:
            return list(result.itertuples(index=False, name=None))


def collect_neighbors(
        archive: SceneArchive,
        scene: ID,
        stac_check_exist: bool = True
) -> list[str]:
    """
    Collect a scene's neighboring acquisitions in a data take.
    
    Parameters
    ----------
    archive:
        an open scene archive connection
    scene:
        the Sentinel-1 scene to be checked
    stac_check_exist:
        if `archive` is of type :class:`STACArchive`, check the local existence of the scenes?

    Returns
    -------
        the filenames/URLs of the neighboring scenes
    """
    start, stop = buffer_time(scene.start, scene.stop, seconds=2)
    
    kwargs = {'mindate': start, 'maxdate': stop, 'date_strict': False,
              'sensor': scene.sensor, 'product': scene.product,
              'acquisition_mode': scene.acquisition_mode,
              'return_value': ['scene', 'mindate', 'maxdate']}
    if isinstance(archive, STACArchive):
        kwargs['check_exist'] = stac_check_exist
    
    selection = archive.select(**kwargs)
    neighbors = [x for x in selection if x[1] != scene.start]
    if len(neighbors) > 2:
        # more than two neighbors can exist if multiple versions of the
        # datatake with different slicing exist.
        start_ref = dateparse(scene.start)
        stop_ref = dateparse(scene.stop)
        start_diff = []
        stop_diff = []
        for neighbor, start, stop in neighbors:
            start_diff.append(abs(start_ref - dateparse(stop)))
            stop_diff.append(abs(stop_ref - dateparse(start)))
        predecessor = neighbors[start_diff.index(min(start_diff))]
        successor = neighbors[stop_diff.index(min(stop_diff))]
        neighbors = [predecessor, successor]
    neighbors = [x[0] for x in neighbors]
    for i, neighbor in enumerate(neighbors):
        log.debug(f'neighbor {i + 1}/{len(neighbors)}: {neighbor}')
    return neighbors


def check_acquisition_completeness(
        archive: SceneArchive,
        scenes: list[ID]
) -> None:
    """
    Check presence of neighboring acquisitions.
    Check that for each scene a predecessor and successor can be queried
    from the database unless the scene is at the start or end of the data take.
    This ensures that no scene that could be covering an area of interest is missed
    during processing. In case a scene is suspected to be missing, the Alaska Satellite Facility (ASF)
    online catalog is cross-checked.
    An error will only be raised if the locally missing scene is present in the ASF catalog.
    It may happen that a neighbor is missing and this error is not raised if the scene is also
    missing on ASF.

    Parameters
    ----------
    archive:
        an open scene archive connection
    scenes:
        a list of scenes

    Raises
    ------
    RuntimeError

    See Also
    --------
    cesard.search.asf_select
    """
    messages = []
    for scene in scenes:
        log.debug(f'checking acquisition completeness for scene {scene.scene}')
        slice = scene.meta['sliceNumber']
        n_slices = scene.meta['totalSlices']
        groupsize = 3
        has_successor = True
        has_predecessor = True
        
        start, stop = buffer_time(scene.start, scene.stop, seconds=2)
        ref = None
        if slice == 0 or n_slices == 0:
            # NRT slicing mode
            ref = asf_select(sensor=scene.sensor,
                             product=scene.product,
                             acquisition_mode=scene.acquisition_mode,
                             mindate=start,
                             maxdate=stop,
                             return_value='scene')
            if len(ref) > 0:
                ref = [os.path.basename(x).replace('.zip', '.SAFE') for x in ref]
                match = [re.search(scene.pattern, x).groupdict() for x in ref]
                ref_start_min = min([x['start'] for x in match])
                ref_stop_max = max([x['stop'] for x in match])
                if ref_start_min == scene.start:
                    groupsize -= 1
                    has_predecessor = False
                if ref_stop_max == scene.stop:
                    groupsize -= 1
                    has_successor = False
            else:
                # don't assume neighbors if no products could be found of ASF
                has_successor = has_predecessor = False
        else:
            if slice == 1:  # first slice in the data take
                groupsize -= 1
                has_predecessor = False
            if slice == n_slices:  # last slice in the data take
                groupsize -= 1
                has_successor = False
        # Do another database selection to get the scene in question as well as its potential
        # predecessor and successor by adding an acquisition time buffer of two seconds.
        group = archive.select(sensor=scene.sensor,
                               product=scene.product,
                               acquisition_mode=scene.acquisition_mode,
                               mindate=start,
                               maxdate=stop,
                               date_strict=False)
        group = identify_many(group)
        # if the number of selected scenes is lower than the expected group size,
        # check whether the predecessor, the successor or both are missing by
        # cross-checking with the ASF database.
        if len(group) < groupsize:
            if ref is None:
                ref = asf_select(sensor=scene.sensor,
                                 product=scene.product,
                                 acquisition_mode=scene.acquisition_mode,
                                 mindate=start,
                                 maxdate=stop,
                                 return_value='scene')
            if len(ref) > 0:
                ref = [os.path.basename(x).replace('.zip', '.SAFE') for x in ref]
                match = [re.search(scene.pattern, x).groupdict() for x in ref]
                ref_start_min = min([x['start'] for x in match])
                ref_stop_max = max([x['stop'] for x in match])
                start_min = min([x.start for x in group])
                stop_max = max([x.stop for x in group])
                missing = []
                if ref_start_min < start < start_min and has_predecessor:
                    missing.append('predecessor')
                if stop_max < stop < ref_stop_max and has_successor:
                    missing.append('successor')
                if len(missing) > 0:
                    base = os.path.basename(scene.scene)
                    messages.append(f'{" and ".join(missing)} acquisition for scene {base}')
    if len(messages) != 0:
        text = '\n - '.join(messages)
        raise RuntimeError(f'missing the following scenes:\n - {text}')
