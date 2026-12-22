"""MarginMRF package compatibility shim.

Author: MarginMRF project team
Created: 2026-12-22
Inputs: none; imports numbered core modules via importlib because Python
        identifiers cannot begin with a digit.
Outputs: public classes, functions and constants re-exported at package level.
"""
import importlib
from pathlib import Path

__version__ = '0.1.0'
_HERE = Path(__file__).resolve().parent
_MODULES = {
    '01': '01_marginmrf_mean_field_model',
    '02': '02_boundary_score_constructions',
    '03': '03_tissue_margin_simulator',
    '04': '04_regime_transportability_simulator',
    '05': '05_affinity_mismatch_simulator',
    '06': '06_her2st_graph_helpers',
    '07': '07_tau_estimators',
    '08': '08_configuration_loader',
}

def _load(tag):
    """Load a numbered core module by its NN_ stem."""
    return importlib.import_module(f'{__name__}.{_MODULES[tag]}')


# Load configuration loader first so every algorithm module can read frozen constants.
_m08 = _load('08')
load_scientific_constants = _m08.load_scientific_constants
get_constant = _m08.get_constant
find_project_root = _m08.find_project_root

# Load core modules in dependency order and export each layer before the next.
_m01 = _load('01')
MarginMRF = _m01.MarginMRF
build_knn_graph = _m01.build_knn_graph
neighbour_mean = _m01.neighbour_mean
estimate_gradient = _m01.estimate_gradient

_m03 = _load('03')
GEOMETRIES = _m03.GEOMETRIES
FIXED_LOADINGS_SEED = _m03.FIXED_LOADINGS_SEED
FIXED_MARKER_PANEL_SIZE = _m03.FIXED_MARKER_PANEL_SIZE
_signed_distance = _m03._signed_distance
simulate_margin = _m03.simulate_margin

_m02 = _load('02')
encoder_embedding = _m02.encoder_embedding
marker_score = _m02.marker_score
select_pc_score = _m02.select_pc_score

_m04 = _load('04')
TAUS = _m04.TAUS
FIXED_LOADINGS_NOISE = _m04.FIXED_LOADINGS_NOISE
TUMOR_IDX = _m04.TUMOR_IDX
STROMAL_IDX = _m04.STROMAL_IDX
dataset_index = _m04.dataset_index
simulate_exp009 = _m04.simulate_exp009
domain_inside_diagnostics = _m04.domain_inside_diagnostics

_m05 = _load('05')
generate_mismatch = _m05.generate_mismatch

_m06 = _load('06')
boundary_true_from_grid = _m06.boundary_true_from_grid

_m07 = _load('07')
estimate_signed_distance = _m07.estimate_signed_distance
fit_tau_profile = _m07.fit_tau_profile
