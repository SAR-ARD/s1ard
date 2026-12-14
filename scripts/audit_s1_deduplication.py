"""Inventory a local Sentinel-1 GeoParquet snapshot and run production deduplication.

Run with s1ard installed, for example:

    python scripts/audit_s1_deduplication.py '/archive/**/*.parquet' audit.duckdb

Stages A and B write a new database. Input Parquet files are read only.
Inspect audit_run, input_files, metadata, product_metadata, inventory,
metadata_anomalies, product_batches and selection in the output database.
Row IDs identify a file in the sorted snapshot and its zero-based row position.

Optional columns may be absent from individual inputs. Conflicting physical
types for the same catalog property stop the audit to avoid implicit coercion.
Batch size is a target. Interacting rows stay together even above the target.
If Stage B fails, the inventory and the error remain available for diagnosis.
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import inspect
import glob
import json
import platform
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import duckdb
import pandas as pd

from s1ard.search import _filter_s1_duplicates, _s1_product_identity


# Figure 3-7, Sentinel-1 Product Specification (S1-RS-MDA-52-7441) Issue/Revision 3/16/2.
# Keep this parser independent of the production SAFE pattern.
NAME_FIELDS = {
    'name_sensor': r'S1[ABCD]',
    'name_mode': r'IW|EW|WV|IM|EN|[SN][1-6]',
    'name_product': r'SLC|GRD|OCN',
    'name_resolution': r'[FHM_]',
    'name_level': r'[12]',
    'name_class': r'[SA]',
    'name_polarization': r'SH|SV|DH|DV|HH|HV|VV|VH',
    'name_start': r'[0-9]{8}T[0-9]{6}',
    'name_stop': r'[0-9]{8}T[0-9]{6}',
    'name_orbit': r'[0-9]{6}',
    'name_datatake': r'[0-9A-F]{6}',
    'name_product_id': r'[0-9A-F]{4}',
}
PARTS = [f'({pattern})' for pattern in NAME_FIELDS.values()]
NAME_PATTERN = (
    '^' + '_'.join([*PARTS[:2], ''.join(PARTS[2:4]), ''.join(PARTS[4:7]), *PARTS[7:]]) + '$'
)
# Original DuckDB values are kept in metadata, even if an audit check cannot parse them.
PROPERTIES = {
    'platform': ('platform', 'VARCHAR'),
    'frame_number': ('s1:datatake', 'VARCHAR'),
    'slice_number': ('s1:slice_number', 'BIGINT'),
    'total_slices': ('s1:total_slices', 'BIGINT'),
    'processing_date': ('s1:processing_date', 'TIMESTAMP'),
    'created': ('created', 'TIMESTAMP'),
    'start_datetime': ('start_datetime', 'TIMESTAMP'),
    'end_datetime': ('end_datetime', 'TIMESTAMP'),
    'acquisition_mode': ('sar:instrument_mode', 'VARCHAR'),
    'product_type': ('sar:product_type', 'VARCHAR'),
    'polarizations': ('sar:polarizations', 'VARCHAR[]'),
    'absolute_orbit': ('sat:absolute_orbit', 'BIGINT'),
}
PLATFORMS = {f'sentinel-1{letter.lower()}': f'S1{letter}' for letter in 'ABCD'}
POLARIZATIONS = {
    'SH': ['HH'], 'SV': ['VV'], 'DH': ['HH', 'HV'], 'DV': ['VH', 'VV'],
    'HH': ['HH'], 'HV': ['HV'], 'VV': ['VV'], 'VH': ['VH'],
}
INTEGERS = {
    'TINYINT', 'SMALLINT', 'INTEGER', 'BIGINT', 'HUGEINT',
    'UTINYINT', 'USMALLINT', 'UINTEGER', 'UBIGINT', 'UHUGEINT',
}


def peak_rss_bytes():
    """Return process-wide peak resident memory, including DuckDB allocations."""
    if sys.platform == 'win32':
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [
                ('cb', wintypes.DWORD), ('faults', wintypes.DWORD),
                *[(name, ctypes.c_size_t) for name in (
                    'peak_working_set', 'working_set', 'quota_peak_paged', 'quota_paged',
                    'quota_peak_nonpaged', 'quota_nonpaged', 'pagefile', 'peak_pagefile',
                )],
            ]

        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        get_process = ctypes.windll.kernel32.GetCurrentProcess
        get_process.restype = wintypes.HANDLE
        get_memory = ctypes.windll.psapi.GetProcessMemoryInfo
        get_memory.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        if not get_memory(get_process(), ctypes.byref(counters), counters.cb):
            raise ctypes.WinError()
        return counters.peak_working_set

    import resource

    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == 'darwin' else peak * 1024


def snapshot(pattern):
    """Freeze local paths and filesystem metadata before scanning any file."""
    paths = sorted({Path(name).resolve() for name in glob.glob(pattern, recursive=True) if Path(name).is_file()})
    files = {}
    for path in paths:
        stat = path.stat()
        files[str(path)] = (stat.st_size, stat.st_mtime_ns)
    return files


def record(db, **values):
    db.executemany('INSERT OR REPLACE INTO audit_run VALUES (?, ?)', [
        (key, json.dumps(value)) for key, value in values.items()
    ])


def quote_column(name):
    return '"' + name.replace('"', '""') + '"'


def read_metadata(db, files):
    """Project metadata only and preserve native column types across the snapshot."""
    aliases = {}
    types = {}
    sources = defaultdict(list)
    for filename in files:
        schema = {
            name.lower(): (name, dtype)
            for name, dtype, *_ in db.execute('DESCRIBE SELECT * FROM read_parquet(?)', [filename]).fetchall()
        }
        relevant = {key: schema[key.lower()] for key, _ in PROPERTIES.values() if key.lower() in schema}
        db.execute('UPDATE input_files SET column_types = ? WHERE filename = ?', [
            json.dumps({**{key: dtype for key, (_, dtype) in relevant.items()},
                        **({'assets': schema['assets'][1]} if 'assets' in schema else {})}), filename,
        ])
        for key, (_, dtype) in relevant.items():
            previous = types.setdefault(key, dtype)
            if previous != dtype:
                raise ValueError(f'Incompatible types for {key} in snapshot: {previous} and {dtype} ({filename})')
        assets = schema.get('assets')
        sources[(assets, tuple(relevant.items()))].append(filename)

    # Parquet exports can omit properties. Assign typed NULLs only to absent columns.
    for index, ((assets, mapped), paths) in enumerate(sources.items()):
        mapping = dict(mapped)
        raw_assets = f'TRY_CAST(p.{quote_column(assets[0])} AS JSON)' if assets else 'NULL::JSON'
        assets_present = f'p.{quote_column(assets[0])} IS NOT NULL' if assets else 'false'
        fields = []
        for alias, (key, fallback_type) in PROPERTIES.items():
            dtype = types.get(key, fallback_type)
            aliases[alias] = dtype
            expression = f'p.{quote_column(mapping[key][0])}' if key in mapping else f'NULL::{dtype}'
            fields.append(f'{expression} AS {alias}')
        statement = 'CREATE TABLE metadata AS' if index == 0 else 'INSERT INTO metadata'
        db.execute(f'''
            {statement}
            SELECT f.file_id || ':' || p.file_row_number AS row_id,
                   f.file_id, p.file_row_number, {assets_present} AS assets_present,
                   {raw_assets} IS NOT NULL AS assets_valid,
                   json_extract_string({raw_assets}, '$.folder.href') AS scene_href,
                   replace(scene_href, 'file://', '') AS scene,
                   {', '.join(fields)}
            FROM read_parquet(?, filename=true, file_row_number=true) p
            JOIN input_files f USING (filename)
        ''', [paths])
    return aliases


def production_key(scene):
    family, _, _, _, _, datatake = _s1_product_identity(scene)
    return f'{family}|{datatake}' if family is not None else None


def analyze_names(db, types):
    """Parse names independently and materialize catalog consistency checks."""
    db.create_function('audit_production_key', production_key, ['VARCHAR'], 'VARCHAR', null_handling='special')
    db.execute('''
        CREATE TEMP MACRO audit_basename(scene) AS
            regexp_replace(replace(rtrim(scene, '/\\'), chr(92), '/'), '^.*/', '')
    ''')
    groups = json.dumps(list(NAME_FIELDS)).replace('"', "'")
    fields = ', '.join(f"NULLIF(parts.{name}, '') AS {name}" for name in NAME_FIELDS)
    sensor_case = ' '.join(f"WHEN '{raw}' THEN '{sensor}'" for raw, sensor in PLATFORMS.items())
    pol_case = ' '.join(f"WHEN '{name}' THEN {values!r}" for name, values in POLARIZATIONS.items())
    db.execute(f'''
        CREATE TABLE product_metadata AS
        WITH names AS (
            SELECT row_id, regexp_replace(audit_basename(scene), '\\.(SAFE|ZIP)$', '', 'i') AS product_id,
                   audit_production_key(scene) AS production_key
            FROM metadata
        ), parsed AS (
            SELECT *, regexp_extract(product_id, '{NAME_PATTERN}', {groups}) AS parts FROM names
        ), fields AS (
            SELECT row_id, product_id, production_key, {fields} FROM parsed
        )
        SELECT *, CASE WHEN name_sensor IS NOT NULL THEN left(product_id, 16) END AS configuration,
               name_sensor || '_' || name_mode || '_' || name_product AS family,
               split_part(production_key, '|', 1) AS production_family,
               split_part(production_key, '|', 2) AS production_datatake,
               try_strptime(name_start, '%Y%m%dT%H%M%S') AS name_start_time,
               try_strptime(name_stop, '%Y%m%dT%H%M%S') AS name_stop_time
        FROM fields
    ''')

    def slicing_value(column):
        dtype = types[column]
        value = column
        if dtype in INTEGERS:
            return f'{value} >= 0'
        if dtype in ('FLOAT', 'DOUBLE') or dtype.startswith('DECIMAL('):
            return f'isfinite({value}) AND {value} >= 0 AND trunc({value}) = {value}'
        return 'false'

    def slicing_missing(column):
        value = f'm.{column}'
        # The production DataFrame represents both SQL NULL and IEEE NaN as missing.
        if types[column] in ('FLOAT', 'DOUBLE'):
            return f'({value} IS NULL OR isnan({value}))'
        return f'{value} IS NULL'

    number_ok, total_ok = (slicing_value(key) for key in ('slice_number', 'total_slices'))
    number_missing, total_missing = (slicing_missing(key) for key in ('slice_number', 'total_slices'))
    if types['slice_number'] in INTEGERS and types['total_slices'] in INTEGERS:
        number, total = 'm.slice_number', 'm.total_slices'
    else:
        number = 'try_cast(m.slice_number AS DOUBLE)'
        total = 'try_cast(m.total_slices AS DOUBLE)'
    frame = 'upper(trim(CAST(m.frame_number AS VARCHAR)))'
    if types['frame_number'] in INTEGERS:
        frame = "CASE WHEN m.frame_number >= 0 THEN printf('%06X', m.frame_number) END"

    db.execute(f'''
        CREATE TEMP VIEW inventory_checks AS
        SELECT m.*, n.* EXCLUDE (row_id),
               CASE CAST(m.platform AS VARCHAR) {sensor_case} END AS catalog_sensor,
               {frame} AS catalog_datatake,
               try_cast(m.start_datetime AS TIMESTAMPTZ) AS catalog_start,
               try_cast(m.end_datetime AS TIMESTAMPTZ) AS catalog_stop,
               CASE n.name_polarization {pol_case} END AS filename_channels,
               list_sort(list_distinct(regexp_extract_all(
                   upper(CAST(m.polarizations AS VARCHAR)), 'HH|HV|VH|VV'
               ))) AS catalog_channels,
               CASE
                   WHEN {number_missing} AND {total_missing} THEN 'unsliced'
                   WHEN {number_ok} AND {total_ok} AND {number} = 0 AND {total} = 0 THEN 'nrt'
                   WHEN {number_ok} AND {total_ok} AND {number} > 0 AND {number} <= {total} THEN 'regular'
                   ELSE 'unknown'
               END AS slicing_regime,
               CASE WHEN m.processing_date IS NOT NULL THEN 'processing_date'
                    WHEN m.created IS NOT NULL THEN 'created' ELSE 'missing' END AS processing_date_source
        FROM metadata m JOIN product_metadata n USING (row_id)
    ''')
    # A null expression and a failed parse yield different anomaly records.
    checks = [
        ('assets', 'missing', 'NOT assets_present'),
        ('assets', 'invalid_json', 'assets_present AND NOT assets_valid'),
        ('scene', 'missing', 'scene IS NULL'),
        ('scene', 'unrecognized_name', 'scene IS NOT NULL AND configuration IS NULL'),
        ('scene', 'parser_disagreement', '(family IS DISTINCT FROM production_family)'),
        ('name_times', 'invalid_timestamp', 'configuration IS NOT NULL AND (name_start_time IS NULL OR name_stop_time IS NULL)'),
        ('name_times', 'reversed_interval', 'name_stop_time < name_start_time'),
        ('name_resolution', 'invalid_for_product', "(name_resolution = '_') = (name_product = 'GRD')"),
        ('catalog_times', 'reversed_interval', 'catalog_stop < catalog_start'),
        ('platform', 'unrecognized_platform', 'platform IS NOT NULL AND catalog_sensor IS NULL'),
        ('platform', 'name_mismatch', 'catalog_sensor <> name_sensor'),
        ('frame_number', 'name_mismatch', 'catalog_datatake <> name_datatake'),
        ('absolute_orbit', 'name_mismatch', 'try_cast(absolute_orbit AS BIGINT) <> try_cast(name_orbit AS BIGINT)'),
        ('acquisition_mode', 'name_mismatch', """upper(CAST(acquisition_mode AS VARCHAR)) <> name_mode
            AND NOT (upper(CAST(acquisition_mode AS VARCHAR)) = 'SM' AND regexp_full_match(name_mode, 'S[1-6]'))"""),
        ('product_type', 'name_mismatch', 'upper(CAST(product_type AS VARCHAR)) <> name_product'),
        ('polarizations', 'name_mismatch', 'polarizations IS NOT NULL AND catalog_channels <> filename_channels'),
        ('start_datetime', 'name_mismatch', "date_trunc('second', catalog_start) <> name_start_time"),
        ('end_datetime', 'name_mismatch', "date_trunc('second', catalog_stop) <> name_stop_time"),
        ('slice_number', 'invalid_value', f'slice_number IS NOT NULL AND NOT ({number_ok})'),
        ('total_slices', 'invalid_value', f'total_slices IS NOT NULL AND NOT ({total_ok})'),
        ('slicing', 'unknown_regime', "slicing_regime = 'unknown'"),
    ]
    for field in PROPERTIES:
        checks.append((field, 'missing', f'{field} IS NULL'))
    for field in ('start_datetime', 'end_datetime', 'processing_date', 'created'):
        checks.append((field, 'invalid_timestamp', f'{field} IS NOT NULL AND try_cast({field} AS TIMESTAMPTZ) IS NULL'))
    # Unpivot diagnostics in one pass so the inventory does not scan once per check.
    statements = ', '.join(f"CASE WHEN {condition} THEN '{field}|{issue}' END" for field, issue, condition in checks)
    db.execute(f'''
        CREATE TABLE metadata_anomalies AS
        SELECT row_id, split_part(anomaly, '|', 1) AS field, split_part(anomaly, '|', 2) AS issue
        FROM (
            SELECT row_id, unnest([{statements}]) AS anomaly FROM inventory_checks
        ) WHERE anomaly IS NOT NULL
    ''')
    dimensions = ['slicing_regime', 'platform', 'family', 'configuration', 'processing_date_source']
    dimensions_sql = ', '.join(f"struct_pack(category := '{key}', value := {key}::VARCHAR)" for key in dimensions)
    db.execute(f'''
        CREATE TABLE inventory AS
        SELECT entry.category, entry.value, count(*) AS products
        FROM (SELECT unnest([{dimensions_sql}]) AS entry FROM inventory_checks)
        GROUP BY entry.category, entry.value
    ''')


def prepare_batches(db, target):
    """Keep transitive interactions across catalog and filename datatakes together."""
    parents = {}

    def root(key):
        while key in parents:
            parent = parents[key]
            if parent in parents:
                parents[key] = parents[parent]
            key = parent
        return key

    edges = db.execute('''
        WITH identities AS (
            SELECT DISTINCT production_family, production_datatake, frame_number
            FROM inventory_checks WHERE production_key IS NOT NULL AND frame_number IS NOT NULL
        ), anchors AS (
            SELECT *, min(production_datatake) OVER (PARTITION BY production_family, frame_number) AS anchor
            FROM identities
        )
        SELECT DISTINCT production_family, production_datatake, anchor
        FROM anchors WHERE production_datatake <> anchor
        ORDER BY ALL
    ''').fetchall()
    for family, left, right in edges:
        left, right = sorted((root((family, left)), root((family, right))))
        if left != right:
            parents[right] = left

    # Regular and NRT grouping can join encoded datatakes that share a
    # catalog ID. Fallback can join catalog IDs that share an encoded ID.
    # Both are confined to the production family. Merge all transitive links.
    keys = db.execute('''
        SELECT production_family, production_datatake, count(*) FROM product_metadata
        WHERE production_key IS NOT NULL GROUP BY ALL ORDER BY ALL
    ''').fetchall()
    weights = defaultdict(int)
    for family, datatake, count in keys:
        weights[root((family, datatake))] += count
    batches = {}
    batch = batch_size = 0
    for component, count in sorted(weights.items()):
        if batch_size and batch_size + count > target:
            batch += 1
            batch_size = 0
        batches[component] = batch
        batch_size += count
    batch_map = pd.DataFrame(
        [(family, datatake, batches[root((family, datatake))]) for family, datatake, _ in keys],
        columns=['family', 'datatake', 'batch'],
    ).astype({'family': 'string', 'datatake': 'string', 'batch': 'int64'})
    db.register('batches', batch_map)
    db.execute('''
        CREATE TABLE product_batches AS
        SELECT row_id, coalesce(batch, ? + ((row_number() OVER (
            PARTITION BY (batch IS NULL) ORDER BY row_id
        ) - 1) // ?)) AS batch
        FROM product_metadata n LEFT JOIN batches b
            ON n.production_family = b.family AND n.production_datatake = b.datatake
    ''', [batch + 1, target])
    db.unregister('batches')
    return max(weights.values(), default=0)


def run_deduplication(db, target):
    largest_group = prepare_batches(db, target)
    db.execute('CREATE TABLE selection(row_id VARCHAR, retained BOOLEAN)')
    # Store batch order once. DuckDB can skip unrelated row groups on each read.
    db.execute('''
        CREATE TEMP TABLE dedup_input AS
        SELECT b.batch, m.row_id, scene, platform, frame_number AS "frameNumber", slice_number,
               total_slices, processing_date, created, m.file_id, m.file_row_number
        FROM metadata m JOIN product_batches b USING (row_id)
        ORDER BY b.batch, m.file_id, m.file_row_number
    ''')
    batches = db.execute('SELECT DISTINCT batch FROM product_batches ORDER BY batch').fetchall()
    dedup_seconds = 0.0
    largest_batch = 0
    for (batch,) in batches:
        raw = db.execute('''
            SELECT * EXCLUDE (batch, file_id, file_row_number) FROM dedup_input
            WHERE batch = ? ORDER BY file_id, file_row_number
        ''', [batch]).df().set_index('row_id')
        largest_batch = max(largest_batch, len(raw))
        dates = raw['processing_date'].astype(object)
        raw['processing_date'] = dates.where(dates.notna(), raw.pop('created').astype(object))
        raw['sensor'] = raw.pop('platform').map(PLATFORMS)
        before = time.perf_counter()
        retained = _filter_s1_duplicates(raw)
        dedup_seconds += time.perf_counter() - before
        selection = raw.index.to_frame(index=False).assign(retained=raw.index.isin(retained.index))
        db.register('batch_selection', selection)
        try:
            db.execute('INSERT INTO selection SELECT row_id, retained FROM batch_selection')
        finally:
            db.unregister('batch_selection')
    return {'batches': len(batches), 'largest_batch': largest_batch,
            'largest_identified_component': largest_group, 'production_dedup_seconds': dedup_seconds}


def run(pattern, output, batch_rows):
    started = time.perf_counter()
    files = snapshot(pattern)
    if not files:
        raise FileNotFoundError(f'No local files match {pattern!r}')
    if output.exists() or output.is_symlink():
        raise FileExistsError(f'Choose a new DuckDB file; refusing to overwrite {output}')
    try:
        commit = subprocess.check_output(
            ['git', 'rev-parse', 'HEAD'], cwd=Path(__file__).resolve().parent.parent,
            stderr=subprocess.DEVNULL, text=True,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    dependencies = {}
    for package in ('s1ard', 'duckdb', 'pandas', 'numpy', 'pyroSAR', 'python-dateutil'):
        try:
            dependencies[package] = version(package)
        except PackageNotFoundError:
            dependencies[package] = None

    with duckdb.connect(str(output)) as db:
        db.execute("SET TimeZone = 'UTC'")
        db.execute('CREATE TABLE audit_run(key VARCHAR PRIMARY KEY, value JSON)')
        db.execute('''
            CREATE TABLE input_files (
                file_id BIGINT, filename VARCHAR, size_bytes BIGINT, modified_ns BIGINT, column_types JSON
            )
        ''')
        db.executemany('INSERT INTO input_files VALUES (?, ?, ?, ?, NULL)', [
            (i, path, *stats) for i, (path, stats) in enumerate(files.items())
        ])
        algorithm = Path(inspect.getfile(_filter_s1_duplicates))
        record(db, status='inventory', git_commit=commit, dependencies=dependencies,
               algorithm_file=str(algorithm), algorithm_sha256=hashlib.sha256(algorithm.read_bytes()).hexdigest(),
               python=platform.python_version(), input_pattern=pattern, input_files=len(files),
               started_utc=datetime.now(timezone.utc).isoformat(), target_batch_rows=batch_rows)
        try:
            types = read_metadata(db, files)
            analyze_names(db, types)
            if snapshot(pattern) != files:
                raise RuntimeError('The archive file snapshot changed during inventory')
            count = db.execute('SELECT count(*) FROM metadata').fetchone()[0]
            print(f'Inventory: {len(files):,} files, {count:,} products', flush=True)
            print(db.execute('SELECT * FROM inventory ORDER BY category, products DESC, value').df().to_string(index=False),
                  flush=True)
            print(db.execute('''
                SELECT field, issue, count(*) AS products FROM metadata_anomalies
                GROUP BY ALL ORDER BY products DESC, field, issue
            ''').df().to_string(index=False), flush=True)
            record(db, status='deduplication', products_examined=count,
                   inventory_seconds=time.perf_counter() - started, inventory_peak_rss_bytes=peak_rss_bytes())
            stats = run_deduplication(db, batch_rows)
            selected, retained = db.execute('SELECT count(*), count(*) FILTER (WHERE retained) FROM selection').fetchone()
            if selected != count:
                raise RuntimeError(f'Selection recorded {selected} rows for {count} input rows')
            record(db, status='complete', retained=retained, removed=count - retained, **stats)
        except Exception as exc:
            record(db, status='failed', error=f'{type(exc).__name__}: {exc}')
            raise
        finally:
            record(db, runtime_seconds=time.perf_counter() - started, peak_rss_bytes=peak_rss_bytes())

        print(db.execute('SELECT key, value FROM audit_run ORDER BY key').df().to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pattern', help='quoted local GeoParquet glob, including ** for recursion')
    parser.add_argument('database', type=Path, help='new DuckDB database file')
    parser.add_argument('--batch-rows', type=int, default=100_000,
                        help='target batch size; an interacting group is never split')
    args = parser.parse_args()
    if args.batch_rows < 1:
        parser.error('--batch-rows must be positive')
    try:
        run(args.pattern, args.database, args.batch_rows)
    except (duckdb.Error, OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f'Audit failed: {exc}\n')


if __name__ == '__main__':
    main()
