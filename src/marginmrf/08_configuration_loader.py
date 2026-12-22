# Purpose: Configuration loader (core library module).
# Author: MarginMRF project team
# Created: 2026-12-22
# Inputs: versioned configuration (configs/scientific_constants_v01.json and
#          experiment configs), previously frozen metrics/metadata files, and
#          command-line arguments where applicable.
# Outputs: deterministic metrics, tables, figures or validation receipts written
#          under the project root; see module docstring and function signatures.
"""Configuration loader for frozen scientific design constants.

Author: MarginMRF project team
Created: 2026-12-22
Inputs: config_path (optional Path/str; defaults to configs/scientific_constants_v01.json
        resolved from the project root).
Outputs: load_scientific_constants() -> dict with sections marginmrf_model,
         simulation and statistics; get_constant(section, key) -> scalar or list.
"""
from __future__ import annotations
import json
from pathlib import Path

CONFIG_RELATIVE_PATH = Path('configs') / 'scientific_constants_v01.json'


def find_project_root() -> Path:
    """Return the project root containing configs/ and src/."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'configs' / 'scientific_constants_v01.json').exists():
            return parent
    raise FileNotFoundError('scientific_constants_v01.json not found under any parent')


def load_scientific_constants(config_path=None) -> dict:
    """Read frozen scientific constants from the versioned JSON configuration."""
    path = Path(config_path) if config_path is not None else find_project_root() / CONFIG_RELATIVE_PATH
    with path.open('r', encoding='utf-8') as fh:
        return json.load(fh)


def get_constant(section: str, key: str, default=None, config_path=None):
    """Look up one frozen constant; return default only when explicitly supplied."""
    data = load_scientific_constants(config_path)
    if key is None:
        return data[section]
    try:
        return data[section][key]
    except KeyError as exc:
        if default is not None:
            return default
        raise KeyError(f'Missing frozen constant {section}.{key}') from exc
