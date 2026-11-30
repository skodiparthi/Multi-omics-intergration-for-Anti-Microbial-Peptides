"""Strict input contracts and reproducibility utilities."""
from pathlib import Path
import hashlib
import json
import pandas as pd


def read_table(path: Path, required: list[str], keys: list[str]) -> pd.DataFrame:
    frame = pd.read_csv(path, dtype={key: 'string' for key in keys})
    missing = set(required) - set(frame.columns)
    if missing:
        raise ValueError(f'{path.name}: missing columns {sorted(missing)}')
    if frame[keys].isna().any().any() or frame.duplicated(keys).any():
        raise ValueError(f'{path.name}: null or duplicate keys {keys}')
    return frame


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def manifest(paths: list[Path], root: Path) -> list[dict]:
    return [{'file': str(p.relative_to(root)), 'bytes': p.stat().st_size,
             'sha256': sha256(p)} for p in sorted(paths)]


def write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def require_subset(child: pd.DataFrame, parent: pd.DataFrame, keys: list[str], label: str) -> None:
    orphan = child[keys].drop_duplicates().merge(parent[keys].drop_duplicates(), on=keys,
                                               how='left', indicator=True)
    if orphan['_merge'].ne('both').any():
        raise ValueError(f'{label}: unmatched identifiers')
