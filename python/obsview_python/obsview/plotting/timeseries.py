#Module for creating the time series plot (usual time length is one month) for data averaged globally 
import math
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import calendar
from datetime import datetime, timezone, timedelta

from ..config import Config
from ..reference import Reference, Observation
from ..loading.timeseriesdata import TimeSeriesData


def _default_time_range(datetimes):
    """
    Compute the x-axis plotting range based on data span:
    1. Single calendar month -> full calendar month (Day 1 00Z to Last Day 18Z).
    2. Multi-month, < 31 days -> start at 00Z of first day, pad to +31 days at 18Z.
    3. Multi-month, >= 31 days -> exact data start to exact data end.
    """
    first = min(datetimes)
    last = max(datetimes)

    # Case 1: Data falls entirely within a single calendar month (e.g., Feb 02 - Feb 10)
    if first.year == last.year and first.month == last.month:
        start = datetime(first.year, first.month, 1, 0, 0, tzinfo=first.tzinfo)
        last_day = calendar.monthrange(first.year, first.month)[1]
        end = datetime(first.year, first.month, last_day, 18, 0, tzinfo=first.tzinfo)
        return start, end

    # Case 2: Crosses month boundary, but span is less than 31 days (e.g., Dec 25 - Jan 10)
    if (last - first) < timedelta(days=31):
        start = datetime(first.year, first.month, first.day, 0, 0, tzinfo=first.tzinfo)
        end = start + timedelta(days=31, hours=18)
        return start, end

    # Case 3: Multi-month span >= 31 days (e.g., Jan 01 06Z - Mar 10 18Z)
    return first, last




def _default_month_range(datetimes):
    """
    Compute the default plotting range: the full calendar month containing
    the earliest datetime, from day 1 00Z through the last 18Z synoptic slot.
    """
    first = min(datetimes)
    start = datetime(first.year, first.month, 1, 0, 0, tzinfo=first.tzinfo)

    # Last day of that month, final 6-hourly synoptic slot (18Z).
    last_day = calendar.monthrange(first.year, first.month)[1]
    end = datetime(first.year, first.month, last_day, 18, 0, tzinfo=first.tzinfo)
    return start, end




def _channel_index(ts: TimeSeriesData, channel: int) -> int:
    """
    Find the array index of `channel` within the shared channel axis.
    Channels are assumed identical across files, so we read them from the
    first file's binned pass data.
    """
    labels = ts.pass_data[0].bin_labels
    idx = np.where(labels == channel)[0]
    if idx.size == 0:
        raise ValueError(f"Channel {channel} not found in {labels}")
    return int(idx[0])

def plot_series(ts: TimeSeriesData,
                cfg: Config,
                obs: Observation,
                ref: Reference,
                channel: int,
                start: datetime = None,
                end: datetime = None):
    """
    Build the 3-panel time series figure for a single channel.

    The x-axis spans the full requested time range (default: the calendar
    month containing the first file), so missing synoptic times appear as
    empty gaps rather than compressing the axis.

    Parameters
    ----------
    start, end : datetime or None
        Explicit plotting range. If None, defaults to the full calendar
        month containing the earliest datetime in `ts`.
    """
    ci = _channel_index(ts, channel)
    
    tick_interval = cfg.plots.time_series.date_tick_interval_days
    data_src = ref.get_instrument_title(obs.instrument)
    data_type = ref.get_variable_title(obs.varname)


    starttime = ts.pass_data[0].ts_range[0]
    endtime = ts.pass_data[0].ts_range[1]
    region = "Global"

    # Full time range for the x-axis (independent of how many files exist).
    if start is None or end is None:
        default_start, default_end = _default_time_range(ts.datetimes)
        start = start or default_start
        end = end or default_end

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
    
    title = f"Exp: {ts.pass_data[0].data.exp} | {starttime.strftime('%d%b%Y %HZ')} - {endtime.strftime('%d%b%Y %HZ')}"
    
    if obs.level_type == "channel":
        title2 = f"{data_src} - {data_type}: channel {channel} ({region})"
    elif obs.level_type == "pressure":
        title2 = f"{data_src} - {data_type}: level {channel} hPa ({region})"
    elif obs.level_type == "surface":
        title2 = f"{data_src} - {data_type}: level {channel} ({region})"

    plt.suptitle(title, fontsize=16, fontweight="bold",y = 0.98, ha="center")
    fig.text(0.5,0.91, title2, fontsize = 16, fontweight = "bold", color = "blue", ha = "center")

    times = ts.datetimes

    _series_counts_panel(ax1, ts, times, ci)
    _series_residuals_panel(ax2, ts, times, ci)
    _series_cost_panel(ax3, ts, times, ci)

    # Pin every panel to the full range so gaps are preserved.
    # (sharex=True means setting one propagates to all three.)
    ax3.set_xlim(start, end)

    # Calculate dynamic tick interval to maintain ~16 ticks regardless of span
    total_days = (end - start).days + 1
    target_ticks = cfg.plots.time_series.num_date_ticks
    dynamic_interval = max(tick_interval, math.ceil(total_days / target_ticks))

    # Sparse, readable date ticks across the full month
    # style (odd days: 01Mar, 03Mar, ...).
    ax3.xaxis.set_major_locator(mdates.DayLocator(interval = dynamic_interval))
    ax3.xaxis.set_major_formatter(mdates.DateFormatter("%d%b"))
    fig.autofmt_xdate(rotation=0, ha="center")

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.subplots_adjust(top = 0.82)
    return fig


def _series_counts_panel(ax, ts: TimeSeriesData, times, ci: int):
    """Panel 1: used vs. not-used observation counts for the channel."""
    # Used counts come from the pass StatisticsData per time.
    used = np.array([s.nobs[ci] for s in ts.pass_stats])

    # Fail data has no StatisticsData, so count per time from bin_indices.
    unused = np.array([
        np.bincount(bd.bin_indices,
                    minlength=len(bd.bin_labels))[ci]
        for bd in ts.fail_data
    ])

    # 6-hour synoptic spacing = 0.25 day; narrow slightly so bars separate.
    w = 0.20

    # Not-used underneath (red), used on top (green).
    ax.bar(times, unused, width=w, color="red", label="Not used", zorder=1)
    ax.bar(times, used, width=w, color="green", alpha=0.7,
           label="Used", zorder=2)

    ax.set_title("Data counts:", loc="left", fontsize=10)
    ax.grid(True, axis="y", linestyle="--", alpha=0.4)
    ax.legend(loc="upper right", fontsize=8, ncol=2)


def _series_residuals_panel(ax, ts: TimeSeriesData, times, ci: int):
    """Panel 2: rms & mean of O-B and O-A for the channel."""
    rms_omb  = np.array([s.rms_omb[ci]  for s in ts.pass_stats])
    rms_oma  = np.array([s.rms_oma[ci]  for s in ts.pass_stats])
    mean_omb = np.array([s.mean_omb[ci] for s in ts.pass_stats])
    mean_oma = np.array([s.mean_oma[ci] for s in ts.pass_stats])

    w = 0.20
    ax.bar(times, rms_omb,  width=w, color="blue",   label="rms(O-B)",  zorder=1)
    ax.bar(times, rms_oma,  width=w, color="red",    label="rms(O-A)",  zorder=2)
    ax.bar(times, mean_omb, width=w, color="cyan",   label="mean(O-B)", zorder=3)
    ax.bar(times, mean_oma, width=w, color="orange", label="mean(O-A)", zorder=4)

    ax.axhline(0, color="black", linewidth=0.6)
    ax.set_title("Data residuals:", loc="left", fontsize=10)
    ax.grid(True, axis="y", linestyle="--", alpha=0.4)
    ax.legend(loc="upper right", fontsize=8, ncol=4)


def _series_cost_panel(ax, ts: TimeSeriesData, times, ci: int):
    """Panel 3: Jo/p for O-B and O-A for the channel."""
    job = np.array([s.mean_job[ci] for s in ts.pass_stats])
    joa = np.array([s.mean_joa[ci] for s in ts.pass_stats])

    w = 0.20
    ax.bar(times, job, width=w, color="blue", label="Jo(O-B)/p", zorder=1)
    ax.bar(times, joa, width=w, color="red",  label="Jo(O-A)/p", zorder=2)

    ax.set_title("Normalized cost:", loc="left", fontsize=10)
    ax.grid(True, axis="y", linestyle="--", alpha=0.4)
    ax.legend(loc="upper right", fontsize=8, ncol=2)


