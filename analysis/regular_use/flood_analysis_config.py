"""
Configuration file for flood analysis and plotting.
EVENT_CONFIG is used for mapping event names to their parameters e.g. 
specific folder paths where sfincs_output_hmax_AllTime.tif is located.

Update as needed before running flood_analysis_script.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

#--------------------------------------------------------------------------------------------------
# Event to select from config
EVENT_NAME = "Somerset_Winter201314"

# Scenarios are analysed in this order; comparisons use P1_Factual as the reference.
SCENARIOS = ["P2_CF_both", "P3_CF_precip", "P4_CF_SL", "P1_Factual", "P5_Future_precip"]
REFERENCE_SCENARIO = "P1_Factual"
pairs = [
    (REFERENCE_SCENARIO, scenario)
    for scenario in SCENARIOS
    if scenario != REFERENCE_SCENARIO
]
SCENARIO_COLORS = {
    "P1_Factual": "#ff7f0e",
    "P2_CF_both": "#1f77b4",
    "P3_CF_precip": "#9467bd",
    "P4_CF_SL": "#d62728",
    "P5_Future_precip": "#2ca02c",
}

# Depth threshold over which to consider flood extent
FLOOD_THRESHOLD = 0.3  # meters

EXPECTED_CELL_AREA = 100  # square meters

#--------------------------------------------------------------------------------------------------
# For plots
# Somerset - domain matched to that of precip inputs
somerset_domain = {
    "lat_min": 50.9,
    "lat_max": 51.2,
    "lon_min": -3.1,
    "lon_max": -2.6,
}

somerset_cities = [
    {"name": "Taunton", "lat": 51.0153, "lon": -3.1060},
    {"name": "Bridgwater", "lat": 51.1250, "lon": -3.0000},
    {"name": "Glastonbury", "lat": 51.1470, "lon": -2.7170},
]

# Colormaps for plots
flood_levels = np.arange(0, 5, 0.5)
flood_cmap = plt.cm.Blues

# Difference levels comparative flood maps showing depth differences
dif_min = 0
dif_max = 0.1
diff_levels = np.linspace(dif_min, dif_max, 11)
diff_cmap = plt.cm.Blues

#--------------------------------------------------------------------------------------------------
# Map event name to specific directories and configuration dictionaries
EVENT_CONFIG = {
    "Somerset_Winter201314": {
        "base_path": Path("/home/azureuser/cloudfiles/code/Users/eloise.matthews/03_Runs/somerset/"),
        "output_dir": Path("/home/azureuser/cloudfiles/code/Users/eloise.matthews/analysis_outputs/paper"),
        "P1_Factual": "P1_FacPr_FacSL/sfincs/event_ceh_gear_hourly_factual_relative_gtsm_codec_reanalysis_10min_v3/plot_output",  # subfolder name for each scenario provided in SCENARIOS list - keys must match scenario names
        "P2_CF_both": "P2_CFPr_CFSL/sfincs/event_ceh_gear_hourly_counterfactual_counterfactual_relative_gtsm_codec_reanalysis_10min_v3/plot_output",      
        "P3_CF_precip": "P3_CFPr_FacSL/sfincs/event_ceh_gear_hourly_counterfactual_factual_relative_gtsm_codec_reanalysis_10min_v3/plot_output",
        "P4_CF_SL": "P4_FacPr_CFSL/sfincs/event_ceh_gear_hourly_counterfactual_relative_gtsm_codec_reanalysis_10min_v3/plot_output",
        "P5_Future_precip": "P5_FutPr_FacSL/sfincs/event_ceh_gear_hourly_future_factual_relative_gtsm_codec_reanalysis_10min_v3/plot_output",
        "title": "Somerset Winter 2013-14",
        "domain": somerset_domain,
        "cities": somerset_cities,
        "shapefile": Path("/home/azureuser/cloudfiles/code/Users/eloise.matthews/local_data/static/somerset_shape/new_analysis_polygon.shp"),
    },
}
