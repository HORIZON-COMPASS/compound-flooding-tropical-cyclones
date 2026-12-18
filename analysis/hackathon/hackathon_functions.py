"""
Functions for the flood analysis notebook for the Somerset Levels COMPASS hackathon challenge.
"""
import glob
import re
from datetime import datetime
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.io.shapereader as shpreader
import matplotlib.pyplot as plt
import numpy as np
import rioxarray as rxr
import xarray as xr
from cartopy.io.img_tiles import OSM
from cartopy.mpl.ticker import LatitudeFormatter, LongitudeFormatter
from pyproj import Transformer
from shapely import contains_xy


def load_file(file):
    """
    Load a flood model output file.

    Parameters:
    file (pathlib.Path): Path to the .tif file

    Returns:
    zsmax (xarray.DataArray): The loaded flood data
    original_crs (pyproj.CRS): The original coordinate reference system of the data
    """
    # Check if the file exists before attempting to load it
    if not file.exists():
        raise FileNotFoundError(f"Required file not found: {file}")

    # Load and open the file using rioxarray
    print(f"Loading flood file: {file}...")
    zsmax = rxr.open_rasterio(file)

    # If the data has a 'band' dimension (a raster layer), squeeze it out to leave a 2D array of values
    if "band" in zsmax.dims:
        zsmax = zsmax.squeeze("band", drop=True)

    # Find original coordinate reference system (CRS) of the data
    original_crs = zsmax.rio.crs
    print(f"Original CRS: {original_crs}")

    return zsmax, original_crs


def crop_to_lonlat_domain(zsmax, domain, crs):
    """
    Crop the data to the given domain.

    If the data is in a projected CRS (metres), the lat/lon domain bounds are
    reprojected to match before clipping. If already in EPSG:4326, direct
    coordinate selection is used with automatic handling of axis ordering.

    Parameters:
    zsmax (xarray.DataArray): The data to crop
    domain (dict): Dictionary with keys 'lat_min', 'lat_max', 'lon_min', 'lon_max'
    crs (pyproj.CRS): The coordinate reference system of the data

    Returns:
    zsmax_cropped (xarray.DataArray): The cropped data
    """
    if crs is not None and str(crs) != "EPSG:4326":
        # Reproject the four corners of the bounding box into the data CRS.
        transformer = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        xmin, ymin = transformer.transform(domain["lon_min"], domain["lat_min"])
        xmax, ymax = transformer.transform(domain["lon_max"], domain["lat_max"])
        return zsmax.rio.clip_box(minx=xmin, miny=ymin, maxx=xmax, maxy=ymax)

    # Already in lat/lon — use .sel() with ordering-aware slices.
    x_name = "x" if "x" in zsmax.coords else "lon"
    y_name = "y" if "y" in zsmax.coords else "lat"

    # Extract coordinate values for slicing
    x_vals = zsmax.coords[x_name].values
    y_vals = zsmax.coords[y_name].values

    # Respect coordinate ordering (ascending vs descending).
    x_slice = (
        slice(domain["lon_min"], domain["lon_max"])
        if x_vals[0] <= x_vals[-1]
        else slice(domain["lon_max"], domain["lon_min"])
    )
    y_slice = (
        slice(domain["lat_min"], domain["lat_max"])
        if y_vals[0] <= y_vals[-1]
        else slice(domain["lat_max"], domain["lat_min"])
    )

    # Perform the actual slicing based on the computed slices
    zsmax_cropped = zsmax.sel({x_name: x_slice, y_name: y_slice})

    return zsmax_cropped


def apply_shapefile(zsmax, shapefile):
    """
    To constrain the analysis area further, apply a shapefile mask to the data.

    Parameters:
    zsmax (xarray.DataArray): The data to mask
    shapefile (pathlib.Path): Path to the shapefile

    Returns:
    zsmax_masked (xarray.DataArray): The masked data
    """
    # Load in shape file for cropping
    area_reader = shpreader.Reader(shapefile)
    flood_mask_shp = [record.geometry for record in area_reader.records()]

    # Reproject shapefile
    x, y = np.meshgrid(zsmax.x, zsmax.y)
    lon_lat_area = ccrs.TransverseMercator(
        central_longitude=-2.0,
        central_latitude=49.0,
        false_easting=400000.0,
        false_northing=-100000.0,
        scale_factor=0.9996012717,
    ).transform_points(zsmax.rio.crs, x, y)
    print(f"lon_lat shape: {lon_lat_area.shape}")

    # Create masks for each polygon in the shapefile
    masks_area = [
        contains_xy(flood_mask_shp[i], lon_lat_area[:, :, 0], lon_lat_area[:, :, 1])
        for i in range(len(flood_mask_shp))
    ]
    area_mask = np.logical_or.reduce(masks_area)

    # Save the mask as a dataset
    mask_ds = xr.DataArray(
        area_mask,
        name="flood_area",
        coords={"lat": lon_lat_area[:, 0, 1], "lon": lon_lat_area[0, :, 0]},
    )

    # Apply the mask to the data
    zsmax_masked = zsmax.where(mask_ds.values)

    return zsmax_masked


def get_cell_size(zsmax):
    """
    Get cell size in meters from the original projected CRS to be used in flood extent/volume calculations.

    Parameters:
    zsmax (xarray.DataArray): The data array for which to calculate cell size

    Returns:
    cell_area_m2 (float): Cell area in square meters
    """
    # Calculate cell size in meters based on the differences in x and y coordinates
    try:
        dx = float(np.abs(zsmax.x.diff("x").median()))
        dy = float(np.abs(zsmax.y.diff("y").median()))
        cell_area_m2 = dx * dy
        print(f"Cell size: {dx:.2f} x {dy:.2f} m = {cell_area_m2:.2f} m²")
    except Exception as e:
        cell_area_m2 = np.nan
        print(f"Warning: Could not determine cell size: {e}")

    return cell_area_m2


def add_city_markers(ax, extent, cities, fontsize=8, markersize=50):
    """
    Add city markers to a map if they fall within the plot extent.

    Parameters:
    ax (matplotlib axis): The axis to plot on
    extent (tuple): (minx, maxx, miny, maxy) extent of the plot in EPSG:4326
    cities (list): List of city dictionaries with 'name', 'lat', 'lon' keys
    fontsize (int): Font size for city labels
    markersize (int): Size of city markers

    Returns:
    int: Number of cities plotted
    """
    minx, maxx, miny, maxy = extent

    # Filter cities that fall within the plot extent
    cities_in_extent = []
    for city in cities:
        if minx <= city["lon"] <= maxx and miny <= city["lat"] <= maxy:
            cities_in_extent.append(city)

    if not cities_in_extent:
        return 0

    # Plot city markers
    for city in cities_in_extent:
        ax.scatter(
            city["lon"],
            city["lat"],
            s=markersize,
            c="red",
            marker="o",
            edgecolors="white",
            linewidths=1.5,
            zorder=10,
            alpha=0.8,
        )

        # Add city label with background for better visibility
        # Offset label slightly up and to the right of the marker
        label_offset_x = 0.005  # Degrees longitude
        label_offset_y = 0.005  # Degrees latitude
        ax.text(
            city["lon"] + label_offset_x,
            city["lat"] + label_offset_y,
            city["name"],
            fontsize=fontsize,
            ha="left",
            va="bottom",
            zorder=11,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.7, edgecolor="none"),
        )

    return len(cities_in_extent)


def _degree_ticks(vmin, vmax, n_ticks=5):
    """
    Create evenly spaced degree ticks for axis labelling.

    Parameters:
    vmin (float): Minimum value of the axis
    vmax (float): Maximum value of the axis
    n_ticks (int): Number of ticks to generate

    Returns:
    np.ndarray: Array of tick values
    """
    # Checking if the axis limits are finite and suitably spaced
    if not np.isfinite(vmin) or not np.isfinite(vmax):
        return np.array([])
    if np.isclose(vmin, vmax):
        delta = 0.1
        return np.array([vmin - delta, vmin, vmax + delta])
    
    return np.round(np.linspace(vmin, vmax, n_ticks), 2)


def format_lonlat_axes(ax, extent, label_fontsize=10, tick_fontsize=9):
    """
    Apply longitude/latitude ticks and degree-format labels to a map axis.
    
    Parameters:
    ax (matplotlib axis): The axis to format
    extent (tuple): (minx, maxx, miny, maxy) extent of the plot in EPSG:4326
    label_fontsize (int): Font size for axis labels
    tick_fontsize (int): Font size for tick labels
    """
    minx, maxx, miny, maxy = extent
    ax.set_extent([minx, maxx, miny, maxy], crs=ccrs.PlateCarree())

    # Generate degree ticks for the axis based on the extent
    x_ticks = _degree_ticks(minx, maxx)
    y_ticks = _degree_ticks(miny, maxy)

    # Set the ticks on the axis if they are valid
    if x_ticks.size:
        ax.set_xticks(x_ticks, crs=ccrs.PlateCarree())
    if y_ticks.size:
        ax.set_yticks(y_ticks, crs=ccrs.PlateCarree())

    # Apply the degree format to the axis labels and set font sizes
    ax.xaxis.set_major_formatter(LongitudeFormatter(number_format=".2f", degree_symbol="°"))
    ax.yaxis.set_major_formatter(LatitudeFormatter(number_format=".2f", degree_symbol="°"))
    ax.tick_params(axis="both", labelsize=tick_fontsize)
    ax.set_xlabel("Longitude", fontsize=label_fontsize)
    ax.set_ylabel("Latitude", fontsize=label_fontsize)


def plot_floodmap(zsmax_plot, extent, EVENT_CITY_LIST, EVENT_NAME, 
                  SCENARIO_TITLE, OUTPUT_DIR, flood_levels, flood_cmap):
    """
    Create an individual flood depth map for a given scenario.

    Parameters:
    zsmax_plot (xarray.DataArray): Flood depth data array for the scenario
    extent (tuple): (minx, maxx, miny, maxy) extent of the plot in EPSG:4326
    EVENT_CITY_LIST (list): List of city dictionaries with 'name', 'lat', 'lon' keys
    EVENT_NAME (str): Name of the event for the figure (e.g. Somerset)
    SCENARIO_TITLE (str): Title of the scenario (e.g. factual CEH LiDAR)
    OUTPUT_DIR (pathlib.Path): Directory to save the output figure
    flood_levels (np.ndarray): Levels for flood depth plotting
    flood_cmap (matplotlib colormap): Colormap for flood depth plotting
    """
    print(f"Creating flood map plot for {EVENT_NAME} {SCENARIO_TITLE}...")
    if zsmax_plot is None:
        print(f"No data available for the flood map.")

    fig, ax = plt.subplots(1, 1, figsize=(12, 8),  subplot_kw={"projection": ccrs.PlateCarree()})

    im_plot = zsmax_plot.plot(
        ax=ax,
        levels=flood_levels,
        cmap=flood_cmap,
        add_colorbar=False,
        x="x",
        y="y",
        alpha=0.7,
        zorder=2,
    )
    # Add background imagery using OpenStreetMap
    imagery = OSM()
    ax.add_image(imagery, 12)
    ax.set_aspect("equal")

    # Add city markers
    add_city_markers(ax, extent, EVENT_CITY_LIST, fontsize=9, markersize=60)

    # Format axis labels and ticks as lon/lat degrees
    format_lonlat_axes(ax, extent, label_fontsize=12, tick_fontsize=10)

    # Colorbar
    cbar = plt.colorbar(im_plot, ax=ax, shrink=0.8, pad=0.1)
    cbar.set_label("Max Flood Depth [m]", fontsize=12)

    # Title
    ax.set_title(
        f"Flood Depth - {EVENT_NAME} {SCENARIO_TITLE}",
        fontsize=14,
        fontweight="bold",
        pad=20,
    )

    # Save
    output_file = OUTPUT_DIR / f"sfincs_map_{EVENT_NAME.lower()}_{SCENARIO_TITLE.lower()}.png"
    plt.savefig(output_file, dpi=400, bbox_inches="tight")
    print(f"Flood map saved to: {output_file}")
    plt.show()

    return


def plot_flood_extent_timeseries(MODEL_DIR, OUTPUT_DIR, EVENT_NAME, SCENARIO_TITLE, FLOOD_THRESHOLD, cell_area_m2,  crs, domain=None, shapefile=None):
    """
    Plot flood extent (km²) over time from the per-period floodmaps
    (sfincs_output_hmax_period_*.tif), restricted to the analysis area.

    Parameters:
    MODEL_DIR (pathlib.Path): SFINCS run folder containing the period floodmaps (sfincs_output_hmax_period_*.tif)
    OUTPUT_DIR (pathlib.Path): Folder to save the timeseries plot
    EVENT_NAME (str): Event name for the title
    SCENARIO_TITLE (str): Scenario title for the legend
    FLOOD_THRESHOLD (float): Minimum depth [m] counted as flooded
    cell_area_m2 (float): Area of one cell [m²], e.g. from get_cell_size
    crs (rasterio.crs.CRS): Coordinate reference system of the floodmaps
    domain (dict or None): Event domain (lat_min, lat_max, lon_min, lon_max) to crop to; None uses no crop
    shapefile (pathlib.Path or None): Shapefile limiting the analysis area; None uses no shapefile

    Returns:
    times (list[datetime]), extent_km2 (list[float])
    """
    print(f"Creating flood extent timeseries plot for {EVENT_NAME} {SCENARIO_TITLE} with threshold {FLOOD_THRESHOLD}m...")
    
    # Find all period floodmap files and sort by end time
    pattern = r"_to_(\d{8}_\d{4})\.tif$"
    files = sorted(
        glob.glob(str(Path(MODEL_DIR) / "sfincs_output_hmax_period_*.tif")),
        key=lambda f: re.search(pattern, f).group(1),
    )
    if not files:
        raise FileNotFoundError(f"No period floodmaps found under {MODEL_DIR}")
    
    # Extract times from filenames for plot x axis
    times = [datetime.strptime(re.search(pattern, f).group(1), "%Y%m%d_%H%M") for f in files]

    # Crop to domain and/or shapefile if provided
    geoms = [r.geometry for r in shpreader.Reader(shapefile).records()] if shapefile else None
    extent_km2, area_mask = [], None
    for f in files:
        data = rxr.open_rasterio(f).squeeze("band", drop=True)
        if domain:
            data = crop_to_lonlat_domain(data, domain, crs)
        if area_mask is None:  # grid is identical for every file, so build the mask once
            if geoms:
                x, y = np.meshgrid(data.x, data.y)
                lon_lat = ccrs.TransverseMercator(
                    central_longitude=-2.0,
                    central_latitude=49.0,
                    false_easting=400000.0,
                    false_northing=-100000.0,
                    scale_factor=0.9996012717,
                ).transform_points(data.rio.crs, x, y)
                area_mask = np.logical_or.reduce(
                    [contains_xy(g, lon_lat[:, :, 0], lon_lat[:, :, 1]) for g in geoms]
                )
            else:
                area_mask = np.ones(data.shape, dtype=bool)
        h = np.nan_to_num(data.values.astype("float64"), nan=0.0)
        extent_km2.append(float(((h > FLOOD_THRESHOLD) & area_mask).sum() * cell_area_m2 / 1e6))

    # Plot the timeseries
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(times, extent_km2, marker="o", ms=3, label=SCENARIO_TITLE)
    ax.set(ylabel="Flood extent (km²)", title=f"Flood extent (depth > {FLOOD_THRESHOLD} m)")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.autofmt_xdate()

    # Save
    output_file = OUTPUT_DIR / f"sfincs_timeseries_{EVENT_NAME.lower()}_{SCENARIO_TITLE.lower()}_{FLOOD_THRESHOLD}.png"
    plt.savefig(output_file, dpi=400, bbox_inches="tight")
    print(f"Timeseries saved to: {output_file}")
    plt.show()

    return times, extent_km2
