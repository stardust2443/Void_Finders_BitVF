"""voidpipe: shared configuration and binning utilities for the void analysis.

Phase 0 (2026-11-07): introduced so that box geometry, effective volume,
binning and mean particle separation are defined in ONE place
(configs/run_config.json) instead of being hard-coded per script.
"""
from .config import load_config, Geometry, get_geometry, mps, vsf_bins
