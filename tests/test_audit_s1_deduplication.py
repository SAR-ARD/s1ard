import hashlib
import importlib.util
import json
import subprocess
from pathlib import Path
from unittest.mock import patch

import duckdb
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'scripts' / 'audit_s1_deduplication.py'
spec = importlib.util.spec_from_file_location('audit_s1_deduplication', SCRIPT)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


# This small stand-in tests execution from a Git object and the adapter without
# depending on the presence of main (for example in a shallow checkout).
LEGACY_METHOD = """    def _filter_duplicates(values: pd.DataFrame) -> pd.DataFrame:
        assert set(values) == {'scene', 'sensor', 'frameNumber', 'slice_number', 'total_slices', 'processing_date'}
        assert pd.api.types.is_datetime64_any_dtype(values['processing_date'])
        if '0:0' in values.index:
            assert pd.isna(values.at['0:0', 'processing_date'])
            assert values.at['0:0', 'sensor'] == 'S1A'
        if '0:2' in values.index:
            assert values.at['0:2', 'sensor'] == 'unknown-platform'
        print('legacy diagnostics')
        values['_product_type'] = values['scene'].map(lambda scene: Path(scene).name[:16])
        return values.drop_duplicates(['sensor', 'frameNumber', 'slice_number', 'total_slices'])
"""


@pytest.fixture
def legacy_repo(tmp_path):
    repo = tmp_path / 'legacy_git'
    repo.mkdir()

    def git(*args):
        return subprocess.check_output(['git', *args], cwd=repo, stderr=subprocess.PIPE, text=True).strip()

    git('init')
    git('config', 'core.autocrlf', 'false')
    git('config', 'user.name', 'Audit test')
    git('config', 'user.email', 'audit@example.invalid')
    source = repo / 's1ard' / 'search.py'
    source.parent.mkdir()
    source.write_text(
        'raise AssertionError("Only the selected method should be executed")\n'
        'class STACArchive:\n'
        '    def _filter_duplicates(values):\n'
        '        raise AssertionError("Wrong backend")\n'
        'class STACParquetArchive:\n    @staticmethod\n' + LEGACY_METHOD,
        encoding='utf-8',
        newline='\n',
    )
    git('add', 's1ard/search.py')
    git('-c', 'commit.gpgsign=false', 'commit', '-m', 'Legacy fixture')
    git('tag', 'legacy-parquet')
    commit = git('rev-parse', 'HEAD')
    # The ref must select the committed definition, not the working-tree copy.
    source.write_text('raise RuntimeError("Dirty working copy")\n', encoding='utf-8')
    return repo, commit


@pytest.fixture
def audit_database(tmp_path):
    database = tmp_path / 'audit.duckdb'
    with duckdb.connect(str(database)) as db:
        db.execute('CREATE TABLE audit_run(key VARCHAR PRIMARY KEY, value JSON)')
        db.execute('INSERT INTO audit_run VALUES (?, ?)', ['status', json.dumps('complete')])
        db.execute('''
            CREATE TABLE metadata(
                row_id VARCHAR, file_id BIGINT, file_row_number BIGINT, scene VARCHAR, platform VARCHAR,
                frame_number VARCHAR, slice_number INTEGER, total_slices INTEGER,
                processing_date VARCHAR, created VARCHAR
            )
        ''')
        date = '2020-07-08T01:00:00Z'
        # Multiple product families share a catalog datatake. The two
        # representations of S1A must group together after legacy replacement.
        db.executemany('INSERT INTO metadata VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)', [
            ('1:1', 1, 1, '/catalog/S1A_IW_SLC__1SDV_0004.SAFE', 'sentinel-1a', '03DDAA', 1, 2, date, None),
            ('0:1', 0, 1, '/catalog/S1A_IW_GRDH_1SDV_0001.SAFE', 'S1A', '03DDAA', 1, 2, date, None),
            ('1:0', 1, 0, '/catalog/S1A_IW_GRDH_1SDV_0003.SAFE', 'sentinel-1a', '03DDAA', 2, 2, date, None),
            ('0:0', 0, 0, '/catalog/S1A_IW_GRDH_1SDV_0002.SAFE', 'sentinel-1a', '03DDAA', 1, 2, None, date),
            ('0:2', 0, 2, '/catalog/S1A_EW_GRDM_1SDH_0005.SAFE', 'unknown-platform', '03DDAA', 1, 2, date, None),
            ('1:2', 1, 2, '/catalog/S1A_EW_GRDM_1SDH_0006.SAFE', 'sentinel-1a', '03DDAA', 1, 2, date, None),
        ])
        db.execute("CREATE TABLE product_metadata AS SELECT row_id, 'sentinel' AS marker FROM metadata")
        db.execute('CREATE TABLE product_batches AS SELECT row_id, file_id AS batch FROM metadata')
        db.execute("""
            CREATE TABLE selection AS
            SELECT row_id, row_id IN ('0:1', '1:0', '1:1') AS retained FROM metadata
        """)
    return database


def test_legacy_stage_preserves_datatakes_and_existing_tables(audit_database, legacy_repo, capsys):
    repo, commit = legacy_repo
    protected = ['metadata', 'product_metadata', 'product_batches', 'selection']
    with duckdb.connect(str(audit_database)) as db:
        original = {name: db.execute(f'SELECT * FROM {name} ORDER BY row_id').fetchall() for name in protected}

    with patch.object(audit, '_filter_s1_duplicates', side_effect=AssertionError('Current algorithm reran')):
        summary = audit.run_legacy_parquet(audit_database, 'legacy-parquet', 1, repo=repo)

    assert capsys.readouterr().out == ''
    assert summary['commit'] == commit
    assert summary['algorithm_sha256'] == hashlib.sha256(
        '\n'.join(line[4:] for line in LEGACY_METHOD.split('\n')).encode('utf-8')
    ).hexdigest()
    assert summary['examined'] == 6
    assert summary['retained'] == summary['removed'] == 3
    assert summary['batches'] == 2
    assert summary['largest_batch'] == summary['largest_datatake'] == 5
    assert summary['runtime_seconds'] >= summary['algorithm_seconds'] >= 0
    assert summary['peak_rss_bytes'] > 0
    assert summary['comparison'] == {
        'retained_by_both': 1, 'legacy_only': 2, 'current_only': 2, 'removed_by_both': 1,
    }
    with duckdb.connect(str(audit_database)) as db:
        for name, rows in original.items():
            assert db.execute(f'SELECT * FROM {name} ORDER BY row_id').fetchall() == rows
        assert db.execute('SELECT * FROM selection_legacy_parquet ORDER BY row_id').fetchall() == [
            ('0:0', True), ('0:1', False), ('0:2', True), ('1:0', True), ('1:1', False), ('1:2', False),
        ]
        for key, value in (('status', 'complete'), ('legacy_parquet_commit', commit),
                           ('legacy_parquet_comparison', summary['comparison'])):
            [stored] = db.execute('SELECT value FROM audit_run WHERE key = ?', [key]).fetchone()
            assert json.loads(stored) == value
        with pytest.raises(duckdb.ConstraintException):
            db.execute("INSERT INTO selection_legacy_parquet VALUES ('0:0', false)")

    with pytest.raises(duckdb.CatalogException, match='already exists'):
        audit.run_legacy_parquet(audit_database, 'legacy-parquet', 1, repo=repo)


def test_legacy_stage_keeps_snapshot_when_legacy_date_conversion_fails(audit_database, legacy_repo):
    repo, _ = legacy_repo
    with duckdb.connect(str(audit_database)) as db:
        db.execute("UPDATE metadata SET processing_date = 'not-a-date' WHERE row_id = '0:2'")

    with pytest.raises(RuntimeError, match='Legacy batch .*not-a-date'):
        audit.run_legacy_parquet(audit_database, 'legacy-parquet', 1, repo=repo)

    with duckdb.connect(str(audit_database)) as db:
        assert db.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'selection_legacy_parquet'").fetchone() == (0,)
        assert db.execute('SELECT count(*) FROM selection').fetchone() == (6,)
        assert db.execute("SELECT key FROM audit_run ORDER BY key").fetchall() == [('status',)]


def test_legacy_stage_can_run_on_inventory_without_current_decisions(audit_database, legacy_repo):
    repo, _ = legacy_repo
    with duckdb.connect(str(audit_database)) as db:
        db.execute('DROP TABLE selection')

    summary = audit.run_legacy_parquet(audit_database, 'legacy-parquet', 100, repo=repo)

    assert summary['examined'] == 6
    assert summary['batches'] == 1
    assert summary['comparison'] is None
    assert summary['comparison_unavailable'] == 'Current selection table is absent'
