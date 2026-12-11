from __future__ import annotations

import os
import re
import duckdb
import pandas as pd
from pathlib import Path
from datetime import date, datetime
from dateutil.parser import isoparse, parse as dateparse
from pystac_client import Client
from pystac_client.stac_api_io import StacApiIO
from spatialist.vector import Vector
from shapely.geometry import shape
from pyroSAR.drivers import ID, identify_many
from pyroSAR.archive import SceneArchive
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

    Regular slices have positive integer slicing values with slice number
    at most the total. For duplicate regular slices, the algorithm keeps the
    last processed candidate of the dominant product configuration. NRT
    slices have two zeros and are superseded by regular slices from the same
    datatake regardless of processing date. Unsliced products have two
    missing slicing values. Unknown products have any other combination.

    Unsliced and unknown products, and products missing either sensor or
    datatake identifier, are retained without datatake-based deduplication.

    Returns
    -------
    pandas.DataFrame
        Selected original rows in input order, with their index labels,
        column order, dtypes, and any additional columns preserved.
    """
    datatake_keys = ["sensor", "frameNumber"]
    slicing_keys = ["slice_number", "total_slices"]
    dup_keys = datatake_keys + slicing_keys
    required = ["scene", *dup_keys, "processing_date"]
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
    dt_dtype = work["processing_date"].dtype

    slicing = _classify_s1_slicing(work)
    valid = slicing.isin(["regular", "nrt"])
    for column in slicing_keys:
        work[column] = pd.Series(
            (int(value) if is_valid else value for value, is_valid in zip(work[column], valid)),
            index=work.index, dtype=object,
        )

    identified = work[datatake_keys].notna().all(axis=1)
    sliced = slicing.eq("regular") & identified
    nrt_sliced = slicing.eq("nrt") & identified

    #######################################################################
    # add the product type as separate column, e.g. 'S1A_IW_GRDH_1SDV'
    # it can happen that multiple product types are present in a datatake:
    # e.g. S1A_IW_GRDH_1SDV and S1A_IW_GRDH_1SVH in S1A_03250 (2014-10-12)
    def product_type(scene: pd.Series) -> pd.Series:
        return scene.map(lambda s: Path(s).name[:16])

    work["_product_type"] = product_type(work.loc[sliced, "scene"])
    #######################################################################
    # total_slices is included as deduplication key because some datatakes
    # are split and slice_number and total_slices reset at the split.
    # Example: S1C 05429 (2025-05-28)
    #######################################################################
    # determine the dominant product type
    work["_dominant_product_type"] = (
        work.loc[sliced]
        .groupby(datatake_keys)["_product_type"]
        .transform(lambda s: s.value_counts().idxmax())
    )

    # is the product type compatible with the dominant one?
    type_compatible = (
            work["_product_type"] == work["_dominant_product_type"]
    )
    #######################################################################
    # Determine whether a datatake ever has proper slicing.
    # Proper slicing supersedes NRT slicing regardless of processing date.
    # The result is a boolean Series aligned to the full DataFrame index.
    has_proper_slices = (
        work.loc[identified, datatake_keys].assign(_sliced=sliced)
        .groupby(datatake_keys)["_sliced"]
        .transform("any")
        .reindex(work.index, fill_value=False)
    )
    #######################################################################
    # For datatakes with proper slicing, compute the most recent
    # processing date of any sliced product belonging to that datatake.
    # Preallocating the Series with the correct datetime dtype avoids
    # timezone-related assignment issues.
    latest_sliced_per_dt = pd.Series(pd.NaT, index=work.index, dtype=dt_dtype)
    latest_sliced_per_dt.loc[sliced] = (
        work.loc[sliced]
        .groupby(datatake_keys)["processing_date"]
        .transform("max")
    )
    #######################################################################
    # Identify NRT products to drop.
    # An NRT product is dropped if:
    #   - it is an NRT slice
    #   - the same datatake also has proper slicing
    #
    # Note: it can be that the NRT slicing was processed last. In this case the
    # products with the regular slicing are kept. Example: S1A_031E00.
    drop_nrt = nrt_sliced & has_proper_slices
    #######################################################################
    # Prepare helper Series for deduplicating properly sliced data.
    # - `latest`: Holds the most recent processing date per slice
    # - `has_duplicate`: Flags slice groups that appear more than once
    # Both Series are preallocated to the full index to guarantee
    # alignment-safe boolean logic.
    latest = pd.Series(pd.NaT, index=work.index, dtype=dt_dtype)
    has_duplicate = pd.Series(False, index=work.index)

    #######################################################################
    # For properly sliced data, compute the most recent processing
    # date per (sensor, frameNumber, slice_number, total_slices).
    latest.loc[sliced] = (
        work.loc[sliced]
        .groupby(dup_keys)["processing_date"]
        .transform("max")
    )
    #######################################################################
    # Identify slice groups that actually contain duplicates.
    # Only slices that appear more than once are candidates for
    # deduplication; unique slices are always kept.
    has_duplicate.loc[sliced] = (
        work.loc[sliced]
        .groupby(dup_keys)["processing_date"]
        .transform("size")
        .gt(1)
    )
    #######################################################################
    # Drop sliced products where:
    #   - the product is properly sliced
    #   - the slice has duplicates
    #   - the processing is NOT the most recent one for that slice
    #   - the product type is not the dominant one
    best_idx = (
        work.loc[sliced & type_compatible]
        .sort_values("processing_date")
        .groupby(dup_keys)
        .tail(1)
        .index
    )

    drop_sliced = (
            sliced &
            has_duplicate &
            ~work.index.isin(best_idx)
    )
    #######################################################################
    # Summary logging

    # Datatakes affected by obsolete NRT products
    nrt_affected = (
        work.loc[drop_nrt, datatake_keys]
        .drop_duplicates()
    )
    nrt_affected = [f"{r.sensor}_{r.frameNumber}"
                    for r in nrt_affected.itertuples(index=False)]
    if len(nrt_affected) > 0:
        log.debug(f'datatakes affected by NRT slicing: {nrt_affected}')

    # Datatakes affected by slice deduplication
    sliced_affected = (
        work.loc[drop_sliced, datatake_keys]
        .drop_duplicates()
    )
    sliced_affected = [f"{r.sensor}_{r.frameNumber}"
                       for r in sliced_affected.itertuples(index=False)]
    if len(sliced_affected) > 0:
        print('regularly sliced datatakes affected by duplication:', sliced_affected)
    #######################################################################
    # Apply the positional mask to the original rows and their full schema.
    to_drop = drop_nrt | drop_sliced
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
    def _filter_duplicates(
            values: list[Any]
    ) -> list[Any]:
        tmp = sorted(values, key=lambda x: os.path.basename(x[-2]))
        pattern = '([0-9A-Z_]{16})_([0-9T]{15})_([0-9T]{15})'
        keep = []
        i = 0
        while i < len(tmp):
            group = [tmp[i]]
            base = os.path.basename(tmp[i][-2])
            match1 = re.search(pattern, base).groups()
            j = i + 1
            while j < len(tmp):
                base = os.path.basename(tmp[j][-2])
                match2 = re.search(pattern, base).groups()
                if match1 == match2:
                    group.append(tmp[j])
                    j += 1
                else:
                    break
            if len(group) > 1:
                tproc = [x[-1] for x in group]
                keep.append(group[tproc.index(max(tproc))])
            else:
                keep.append(group[0])
            i = j
        return keep
    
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
    ) -> list[str | bytes] | list[tuple[str | bytes]]:
        """
        Select scenes from the catalog. Duplicates (same acquisition time) are filtered
        by returning only the last processed product. Used STAC property keys:

        - platform
        - start_datetime
        - end_datetime
        - created
        - sar:instrument_mode
        - sar:product_type
        - s1:datatake (custom)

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
        out = []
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
            
            values.append(scene)
            created = dateparse(item.properties['created'])
            values.append(created)
            
            out.append(values)
        
        out = self._filter_duplicates(out)
        
        def reduce(i):
            o = i[:-2]
            return o[0] if len(o) == 1 else tuple(o)
        
        out = [reduce(x) for x in out]
        return out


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
        Select scenes from a STAC catalog's geoparquet dump. Used STAC property keys:

        - platform
        - start_datetime
        - end_datetime
        - sar:instrument_mode
        - sar:product_type
        - s1:datatake (custom)
        - s1:slice_number (custom)
        - s1:total_slices (custom)
        - s1:processing_date (custom)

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
            - processing_date: the processing datetime in UTC formatted as YYYYmmddTHHMMSS
        frameNumber:
            the data take ID in decimal (int) or hexadecimal (str) representation.
            Requires custom STAC key `s1:datatake`.
        filter_antimeridian:
            remove scenes crossing the antimeridian
        filter_duplicates:
            Sentinel-1 scenes are often reprocessed. With this, duplicates can be filtered out.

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
        
        duckdb.install_extension('spatial')
        duckdb.load_extension('spatial')
        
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
        
        return_values_search = return_values.copy()
        for key in ['geometry_wkt', 'processing_date', 'slice_number',
                    'total_slices', 'sensor', 'frameNumber', 'scene']:
            if key not in return_values:
                return_values_search.append(key)
        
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
        sql_where = ' AND '.join(terms)
        sql_return_value = ", ".join([f'{return_value_mapping[x]} as {x}'
                                      for x in return_values_search])
        sql_query = f"""
        SELECT {sql_return_value}
        FROM '{self.files}' WHERE {sql_where}
        """
        result = duckdb.query(sql_query).df()
        lookup_platform_rev = {value: key for key, value in lookup_platform.items()}
        result.replace(to_replace={'sensor': lookup_platform_rev},
                       inplace=True)
        
        # Ensure `processing_date` is a proper datetime dtype.
        result["processing_date"] = pd.to_datetime(result["processing_date"])
        
        if filter_antimeridian:
            result = self._filter_antimeridian(result)
        
        if filter_duplicates:
            result = self._filter_duplicates(result)
        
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
