import matplotlib.pyplot as plt
import numpy as np
import os

def load_series_data(csv_file, x_column, y_column):
    """Load the selected numeric columns from a CSV with one header row."""
    data = np.genfromtxt(csv_file, delimiter=",", skip_header=1, ndmin=2)
    if data.size == 0:
        raise ValueError(f"No data rows found in {csv_file}")
    if (
        x_column >= data.shape[1]
        or y_column >= data.shape[1]
        or x_column < -data.shape[1]
        or y_column < -data.shape[1]
    ):
        raise ValueError(
            f"Requested columns x={x_column}, y={y_column}, but {csv_file} "
            f"contains only {data.shape[1]} columns"
        )
    return data[:, x_column], data[:, y_column]


def choose_tick_spacing(range_value, target_ticks=5.5):
    """
    Automatically choose a nice tick spacing given a data range.
    Aims for approximately target_ticks major ticks across the range.
    Parameters:
    -----------
    range_value : float
        The range of the data (max - min) for the axis.
    target_ticks : float
        The desired number of major ticks across the range (default: 5.5) (5.5 so that it treats 5 and 6 as equivalently valid).
    """
    # if range is zero or negative, just return 1.0 as a default spacing
    if not np.isfinite(range_value) or range_value <= 0:
        return 1.0
    # Determine the order of magnitude of the range by taking the log10 and flooring it
    magnitude = 10 ** np.floor(np.log10(range_value))
    # Define candidate tick spacings as multiples of the magnitude (e.g., 0.1, 0.2, 0.25, 0.5, 1.0, 2.0 times the magnitude)
    tick_options = [0.1, 0.2, 0.25, 0.5, 1.0, 2.0]
    # Start with a default best spacing that is just the magnitude (which would give 1 major tick), and then evaluate each candidate option to see how close it gets to the target number of ticks (the target number of ticks is).
    best_spacing = magnitude * tick_options[0]
    best_score = float("inf")
    for option in tick_options:
        candidate = magnitude * option
        num_ticks = range_value / candidate
        score = abs(num_ticks - target_ticks)
        if score < best_score:
            best_score = score
            best_spacing = candidate
    return best_spacing

def compute_log_limits_and_ticks(data, target_ticks=5.5):
    """
    Compute limits and tick locations for log-scale axis.
    Parameters:
    -----------
    data : array-like
        The data for the axis (must be all positive).
    target_ticks : float
        Target number of ticks (default: 5.5).
    Returns:
    --------
    limits : tuple of (float, float)
        Log-scale limits (min_exp, max_exp) in decades.
    ticks : array-like
        Tick locations in data space (not log space).
    """
    # Filter out non-positive and NaN values
    valid_data = data[(data > 0) & np.isfinite(data)]
    
    if len(valid_data) == 0:
        raise ValueError("No valid positive data for log scale")
    
    # Get log10 range
    log_data = np.log10(valid_data)
    log_min, log_max = np.min(log_data), np.max(log_data)
    log_range = log_max - log_min
    
    # Pad by 10% in log space
    padding = 0.1 * log_range if log_range > 0 else 0.5
    log_bottom_raw = log_min - padding
    log_top_raw = log_max + padding
    
    # Round to nearest integer decade with padding
    log_bottom = np.floor(log_bottom_raw)
    log_top = np.ceil(log_top_raw)
    
    # Generate major ticks at each integer decade
    log_ticks = np.arange(log_bottom, log_top + 1, dtype=int)
    ticks = 10.0 ** log_ticks
    
    limits = (10.0 ** log_bottom, 10.0 ** log_top)
    
    return limits, ticks

def make_plot(
    csv_files,
    x_column,
    y_column,
    output_pdf,
    legend_labels=None,
    x_label="x",
    y_label="y",
    show_legend=True,
    xlim=None,
    ylim=None,
    x_tick_spacing=None,
    y_tick_spacing=None,
    figsize=(3.25, 3.5),
    markersize=4,
    rotation=0,
    aspect_ratio=None,
    is_show=True
):
    """
    Plot selected columns from any number of CSV files.
    Axis limits and tick spacing are calculated automatically unless provided.
    Supports both linear and log scales.
    Parameters:
    -----------
    csv_files : list of str
        List of paths to CSV files (each must have a single header row).
    x_column : int
        Column index for x-axis data.
    y_column : int
        Column index for y-axis data.
    output_pdf : str
        Path where the PDF will be saved.
    legend_labels : list of str, optional
        One label per CSV file. If None, uses each filename without its extension.
    x_label : str
        Label for x-axis (default: "x").
    y_label : str
        Label for y-axis (default: "y").
    show_legend : bool
        Whether to show legend (default: True).
    xlim : tuple of (float, float), optional
        Manual x-axis limits (min, max). If None, automatically calculated.
    ylim : tuple of (float, float), optional
        Manual y-axis limits (min, max). If None, automatically calculated.
    x_tick_spacing : float or "log", optional
        Manual x-axis tick spacing. If None, automatically calculated.
        If "log", applies log10 scale to x-axis. For log scale, all x data must be positive.
        If None, a suitable linear tick spacing is chosen automatically.
    y_tick_spacing : float or "log", optional
        Manual y-axis tick spacing. If None, automatically calculated.
        If "log", applies log10 scale to y-axis. For log scale, all y data must be positive.
        If None, a suitable linear tick spacing is chosen automatically.
    figsize : tuple of (float, float)
        Figure size (default: (3.25, 3.5)).
    markersize : int
        Marker size (default: 4).
    rotation : float
        Rotation angle for y-axis label (default: 0). Set to 90 for vertical label, or 0 for horizontal label. Can be set to any angle for custom orientation.
    """
    # Validate inputs
    if not csv_files or len(csv_files) == 0:
        raise ValueError("csv_files list is empty")
    
    if legend_labels is None:
        legend_labels = [os.path.splitext(os.path.basename(path))[0] for path in csv_files]
    
    if len(legend_labels) != len(csv_files):
        raise ValueError(f"legend_labels length ({len(legend_labels)}) must match csv_files length ({len(csv_files)})")
    
    # Styling: cycle line styles independently from the 8 marker/color combinations.
    linestyles = ["solid", "dashed", "dotted"]
    marker_styles = [
        {"marker": "o", "color": "black", "markerfacecolor": "black", "markeredgecolor": "black"},
        {"marker": "o", "color": "black", "markerfacecolor": "white", "markeredgecolor": "black"},
        {"marker": "s", "color": "black", "markerfacecolor": "black", "markeredgecolor": "black"},
        {"marker": "s", "color": "black", "markerfacecolor": "white", "markeredgecolor": "black"},
        {"marker": "o", "color": "gray", "markerfacecolor": "gray", "markeredgecolor": "gray"},
        {"marker": "o", "color": "gray", "markerfacecolor": "white", "markeredgecolor": "gray"},
        {"marker": "s", "color": "gray", "markerfacecolor": "gray", "markeredgecolor": "gray"},
        {"marker": "s", "color": "gray", "markerfacecolor": "white", "markeredgecolor": "gray"},
    ]
    
    # Read data 
    all_x_data = []
    all_y_data = []
    plot_data = []  # Store tuples of (x_data, y_data) for plotting
    
    for idx, csv_file in enumerate(csv_files):
        x_data, y_data = load_series_data(csv_file, x_column, y_column)
        
        plot_data.append((x_data, y_data))
        all_x_data.extend(x_data)
        all_y_data.extend(y_data)
    
    all_x_data = np.array(all_x_data)
    all_y_data = np.array(all_y_data)
    
    # Ignore non-finite values when calculating axis limits.
    valid_x = all_x_data[np.isfinite(all_x_data)]
    valid_y = all_y_data[np.isfinite(all_y_data)]
    
    if len(valid_x) == 0 or len(valid_y) == 0:
        raise ValueError("No valid finite data found in CSV files")
    
    # Detect log scales
    use_log_x = isinstance(x_tick_spacing, str) and x_tick_spacing.lower() == "log"
    use_log_y = isinstance(y_tick_spacing, str) and y_tick_spacing.lower() == "log"
    
    # Handle x-axis
    if use_log_x:
        if np.any(valid_x <= 0):
            raise ValueError("Cannot use log scale on x-axis: data contains non-positive values")
        automatic_xlim, x_ticks = compute_log_limits_and_ticks(valid_x)
        if xlim is None:
            xlim = automatic_xlim
        else:
            if xlim[0] <= 0 or xlim[1] <= xlim[0]:
                raise ValueError("Log-scale xlim values must be positive and increasing")
            first_tick = np.ceil(np.log10(xlim[0]))
            last_tick = np.floor(np.log10(xlim[1]))
            x_ticks = 10.0 ** np.arange(first_tick, last_tick + 1)
            if len(x_ticks) == 0:
                x_ticks = np.geomspace(xlim[0], xlim[1], 3)
    else:
        x_min, x_max = np.min(valid_x), np.max(valid_x)
        x_range = x_max - x_min
        
        # Calculate automatic tick spacing if not provided
        if x_tick_spacing is None:
            x_tick_spacing = choose_tick_spacing(x_range)
        elif (
            not isinstance(x_tick_spacing, (int, float, np.number))
            or not np.isfinite(x_tick_spacing)
            or x_tick_spacing <= 0
        ):
            raise ValueError("x_tick_spacing must be a positive finite number")
        
        # Determine x-axis limits
        if xlim is None:
            padding = 0.05 * x_range if x_range > 0 else 0.5
            x_bottom_raw = x_min - padding
            x_bottom = np.floor(x_bottom_raw / x_tick_spacing) * x_tick_spacing
            x_top_raw = x_max + padding
            x_top = np.ceil(x_top_raw / x_tick_spacing) * x_tick_spacing
            xlim = (x_bottom, x_top)
        elif xlim[1] <= xlim[0]:
            raise ValueError("xlim values must be increasing")
        
        x_ticks = np.arange(xlim[0], xlim[1] + x_tick_spacing, x_tick_spacing)
    
    # Handle y-axis
    if use_log_y:
        if np.any(valid_y <= 0):
            raise ValueError("Cannot use log scale on y-axis: data contains non-positive values")
        automatic_ylim, y_ticks = compute_log_limits_and_ticks(valid_y)
        if ylim is None:
            ylim = automatic_ylim
        else:
            if ylim[0] <= 0 or ylim[1] <= ylim[0]:
                raise ValueError("Log-scale ylim values must be positive and increasing")
            first_tick = np.ceil(np.log10(ylim[0]))
            last_tick = np.floor(np.log10(ylim[1]))
            y_ticks = 10.0 ** np.arange(first_tick, last_tick + 1)
            if len(y_ticks) == 0:
                y_ticks = np.geomspace(ylim[0], ylim[1], 3)
    else:
        y_min, y_max = np.min(valid_y), np.max(valid_y)
        y_range = y_max - y_min
        
        # Calculate automatic tick spacing if not provided
        if y_tick_spacing is None:
            y_tick_spacing = choose_tick_spacing(y_range)
        elif (
            not isinstance(y_tick_spacing, (int, float, np.number))
            or not np.isfinite(y_tick_spacing)
            or y_tick_spacing <= 0
        ):
            raise ValueError("y_tick_spacing must be a positive finite number")
        
        # Determine y-axis limits
        if ylim is None:
            padding = 0.05 * y_range if y_range > 0 else 0.5
            y_bottom_raw = y_min - padding
            y_bottom_candidate = np.floor(y_bottom_raw / y_tick_spacing) * y_tick_spacing
            
            # If padding is excessive (> 50% of data range), use ceiling instead
            actual_padding = y_min - y_bottom_candidate
            if actual_padding > 0.5 * y_range and y_range > 0:
                y_bottom = np.ceil(y_bottom_raw / y_tick_spacing) * y_tick_spacing
            else:
                y_bottom = y_bottom_candidate
            
            y_top_raw = y_max + padding
            y_top = np.ceil(y_top_raw / y_tick_spacing) * y_tick_spacing
            
            # If data crosses zero, ensure zero is a major tick
            if y_min <= 0 <= y_max:
                y_bottom = np.floor(min(y_bottom, 0) / y_tick_spacing) * y_tick_spacing
                y_top = np.ceil(max(y_top, 0) / y_tick_spacing) * y_tick_spacing
            
            ylim = (y_bottom, y_top)
        elif ylim[1] <= ylim[0]:
            raise ValueError("ylim values must be increasing")
        
        y_ticks = np.arange(ylim[0], ylim[1] + y_tick_spacing, y_tick_spacing)
    
    # Create figure after input validation and range calculation.
    plt.figure(figsize=figsize, constrained_layout=True)

    # Plot data with cycled styles
    for idx, (x_data, y_data) in enumerate(plot_data):
        style_index = idx % len(marker_styles)
        linestyle = linestyles[idx % len(linestyles)]
        style = marker_styles[style_index]

        plt.plot(
            x_data,
            y_data,
            linestyle=linestyle,
            marker=style["marker"],
            color=style["color"],
            markerfacecolor=style["markerfacecolor"],
            markeredgecolor=style["markeredgecolor"],
            label=legend_labels[idx],
            markersize=markersize,
        )
    
    # Set axis scales (log or linear)
    if use_log_x:
        plt.xscale('log')
    if use_log_y:
        plt.yscale('log')
    
    # Set axis labels and limits
    plt.xlabel(x_label, fontsize=10)
    plt.ylabel(y_label, rotation=rotation, ha='right', fontsize=10)
    plt.xlim(xlim)
    plt.ylim(ylim)
    
    # Set tick marks
    plt.xticks(x_ticks)
    plt.yticks(y_ticks)

    # Draw the major grid so the plot has the gray lines across the plotting area.
    # plt.grid(True, which='major', linestyle='-', linewidth=0.5, alpha=0.3)
    
    # Legend
    if show_legend and len(csv_files) > 0:
        # Place legend intelligently: if data is in upper region, use 'best', otherwise upper left
        # For log scales, work in geometric mean space
        if use_log_y:
            valid_y_pos = valid_y[valid_y > 0]
            y_data_midpoint = np.sqrt(np.min(valid_y_pos) * np.max(valid_y_pos))
            y_plot_midpoint = np.sqrt(ylim[0] * ylim[1])
        else:
            y_data_midpoint = (np.min(valid_y) + np.max(valid_y)) / 2.0
            y_plot_midpoint = (ylim[0] + ylim[1]) / 2.0
        legend_loc = 'best' if y_data_midpoint > y_plot_midpoint else 'upper left'
        plt.legend(loc=legend_loc, fontsize=8, framealpha=0.9)
    if aspect_ratio is not None:
        # set equal aspect ratio using plt.gca().set_aspect('equal', adjustable='box')
        plt.gca().set_aspect('equal', adjustable='box')
        
    # Save and close
    plt.savefig(output_pdf, format='pdf', bbox_inches='tight')
    if is_show:
        plt.show()
    plt.close()
    print(f"Saved {output_pdf}")


def configure_matplotlib_style():
    plt.rcParams["font.family"] = "Serif"
    plt.rcParams["font.size"] = 10.0
    plt.rcParams["axes.labelsize"] = 10.0
    plt.rcParams['lines.linewidth'] = 0.75
    plt.rcParams["xtick.minor.visible"] = True
    plt.rcParams["ytick.minor.visible"] = True
    plt.rcParams["xtick.direction"] = plt.rcParams["ytick.direction"] = "in"
    plt.rcParams["xtick.bottom"] = plt.rcParams["xtick.top"] = True
    plt.rcParams["ytick.left"] = plt.rcParams["ytick.right"] = True
    plt.rcParams["xtick.major.width"] = plt.rcParams["ytick.major.width"] = 0.75
    plt.rcParams["xtick.minor.width"] = plt.rcParams["ytick.minor.width"] = 0.75
    plt.rcParams["xtick.major.size"] = plt.rcParams["ytick.major.size"] = 5.0
    plt.rcParams["xtick.minor.size"] = plt.rcParams["ytick.minor.size"] = 2.5
    plt.rcParams["mathtext.fontset"] = "dejavuserif"
    plt.rcParams['figure.dpi'] = 300.0

if __name__ == "__main__":
    configure_matplotlib_style()
    csv_root_dir = "../meshes/csv"
    csv_files = [os.path.join(csv_root_dir, "zeta_0_-.09_.00_D_.00_N_320.csv"), os.path.join(csv_root_dir, "zeta_0_-.09_.00_D_1.00_N_320.csv")]
    make_plot(
        csv_files=csv_files,
        x_column=0,
        y_column=1,
        output_pdf=os.path.join(csv_root_dir, "zeta_0_-.09_.00_D_.00_N_320.pdf"),
        legend_labels=["sharp", "rounded"],
        x_label="$x/R$",
        y_label="$y/R$",
        show_legend=False,
        xlim=(-2, 2),
        ylim=(-2, 2),
        x_tick_spacing=1.0,
        y_tick_spacing=1.0,
        figsize=(3.25, 3.5),
        markersize=0,
        aspect_ratio="equal",
        is_show=True,
    )