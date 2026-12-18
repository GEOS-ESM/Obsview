#Module containing plotting functions to create the 4 pannel statistics plot
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from datetime import datetime
from dataclasses import replace

from ..config import Config
from ..reference import Reference, Observation
from ..processing.binning import BinnedData
from ..stats.statisticsdata import StatisticsData
from ..stats.calc_stats import calculate_stats



#Adjust bar height (0-1 relative to level size)
BAR_H = 0.8

def plot_stats(pass_data: BinnedData, fail_data: BinnedData, stats: StatisticsData, cfg: Config,
               obs: Observation, ref: Reference):
   
    lev_type = pass_data.data.lev_type
    obtype = ref.get_obtype_from_instrument(obs.instrument)
    data_src = ref.get_instrument_title(obs.instrument)
    data_type = ref.get_variable_title(obs.varname)

    domain = "Global"


    #For plotting single time or time range
    if pass_data.is_ts:
        starttime = pass_data.ts_range[0]
        endtime = pass_data.ts_range[1]
        title = f"Exp: {pass_data.data.exp} | {starttime.strftime('%d%b%Y %HZ')} - {endtime.strftime('%d%b%Y %HZ')}"
    else:
        time = pass_data.data.datetime
        title = f"Exp: {pass_data.data.exp} | {time.strftime('%d%b%Y %HZ')}"
    
    title2 = f"{data_src} - {data_type} ({domain})"


    fig = plt.figure(figsize=(10, 7))
    plt.suptitle(title, fontsize=16, fontweight="bold",y = 0.98, ha="center")
    fig.text(0.5,0.91, title2, fontsize = 16, fontweight = "bold", color = "blue", ha = "center")
    

    plt.subplot(2, 2, 1)
    _panel_nobs(pass_data, fail_data, stats, lev_type)

    plt.subplot(2, 2, 2)
    _panel_resstats(pass_data, stats, lev_type, cfg, obtype)

    plt.subplot(2, 2, 3)
    _panel_jo(pass_data, stats, lev_type)

    plt.subplot(2, 2, 4)
    _panel_sigo(pass_data, stats, lev_type, cfg, obtype)
    plt.subplots_adjust(top = 0.86)

    return fig


def _panel_nobs(pass_data: BinnedData, fail_data: BinnedData, stats: StatisticsData, lev_type):
    bar_width = BAR_H

    # Fail counts per bin (fail_data has no StatisticsData).
    n_bins = len(fail_data.bin_labels)
    fail_nobs = fail_data.nobs

    for i in range(n_bins):       #For each level...
        y = range(n_bins)[i]
        # Red (not used) underneath.
        plt.barh(y, fail_nobs[i], height=bar_width,
                 color="red", label="not used" if i == 0 else "", zorder=1)
        # Green (used) on top, semi-transparent so red shows through.
        plt.barh(y, stats.nobs[i], height=bar_width,
                 color="green", alpha=0.7,
                 label="used" if i == 0 else "", zorder=2)

    _apply_level_axis(plt.gca(), pass_data, lev_type, "Observation Count")
    plt.tight_layout()

def _panel_resstats(binned_data, stats, lev_type, cfg: Config, obtype: str):
    n_bins = len(binned_data.bin_labels)
    bar_width = BAR_H*0.8
    offsets = [0.2, -0.2, 0.2, -0.2]

    labels = ["Mean o-b", "Mean o-a", "RMS o-b", "RMS o-a"]
    labeled = {"omb": False, "oma": False, "rms_omb": False, "rms_oma": False}

    for i in range(n_bins):
        y = range(n_bins)[i]
        plt.barh(y + offsets[0] * bar_width, stats.mean_omb[i], height=bar_width,
                 color="cyan", label=labels[0] if not labeled["omb"] else "", zorder = 2)
        labeled["omb"] = True
        plt.barh(y + offsets[1] * bar_width, stats.mean_oma[i], height=bar_width,
                 color="gold", label=labels[1] if not labeled["oma"] else "", zorder = 3)
        labeled["oma"] = True
        plt.barh(y + offsets[2] * bar_width, stats.rms_omb[i], height=bar_width,
                 color="blue", label=labels[2] if not labeled["rms_omb"] else "", zorder = 0)
        labeled["rms_omb"] = True
        plt.barh(y + offsets[3] * bar_width, stats.rms_oma[i], height=bar_width,
                 color="red", label=labels[3] if not labeled["rms_oma"] else "", zorder = 1)
        labeled["rms_oma"] = True

    _apply_level_axis(plt.gca(), binned_data, lev_type, "Mean & RMS of Obs Residuals")

    if cfg.plots.statistics.log_scale_RO:
        if obtype == "gps":
            ax = plt.gca()
            ax.set_xscale('log')
            ax.set_xlabel('(log scale)')
    plt.tight_layout()


def _panel_jo(binned_data, stats, lev_type):
    n_bins = len(binned_data.bin_labels)
    bar_width = BAR_H*0.8
    offsets = [0.2, -0.2]

    labels = ["Jo(b)/p", "Jo(a)/p"]
    labeled = {"job": False, "joa": False}

    for i in range(n_bins):
        y = range(n_bins)[i]
        plt.barh(y + offsets[0] * bar_width, stats.mean_job[i], height=bar_width,
                 color="blue", label=labels[0] if not labeled["job"] else "")
        labeled["job"] = True
        plt.barh(y + offsets[1] * bar_width, stats.mean_joa[i], height=bar_width,
                 color="red", label=labels[1] if not labeled["joa"] else "")
        labeled["joa"] = True

    _apply_level_axis(plt.gca(),binned_data, lev_type, "Jo/p")
    plt.tight_layout()


def _panel_sigo(binned_data, stats, lev_type, cfg: Config, obtype: str):
    n_bins = len(binned_data.bin_labels)
    bar_width = BAR_H*0.8
    offsets = [0.2, 0, -0.2]

    labels = ["sigO", "esigO", "esigB"]
    labeled = {"sigo": False, "esigo": False, "esigb": False}

    for i in range(n_bins):
        y = range(n_bins)[i]
        plt.barh(y + offsets[0] * bar_width, stats.mean_sigo[i], height=bar_width,
                 color="cyan", label=labels[0] if not labeled["sigo"] else "",zorder=0)
        labeled["sigo"] = True
        plt.barh(y + offsets[1] * bar_width, stats.mean_esigo[i], height=bar_width,
                 color="orange", label=labels[1] if not labeled["esigo"] else "",zorder=1)
        labeled["esigo"] = True
        plt.barh(y + offsets[2] * bar_width, stats.mean_esigb[i], height=bar_width,
                 color="black", label=labels[2] if not labeled["esigb"] else "",zorder=2)
        labeled["esigb"] = True

    _apply_level_axis(plt.gca(),binned_data, lev_type, "Prescribed & Estimated Errors")
    if cfg.plots.statistics.log_scale_RO:
        if obtype == "gps":
            ax = plt.gca()
            ax.set_xscale('log')
            ax.set_xlabel('(log scale)')

    plt.tight_layout()
    #plt.ticklabel_format(axis="x", style="sci", scilimits=(0, 10))



def _apply_level_axis(ax, pass_data: BinnedData, lev_type: str, title_base: str):
    ax.set_ylim(-0.5, len(pass_data.bin_labels) - 0.5)

    y_ax = np.arange(len(pass_data.bin_labels))
    labels = [f"{float(val):g}" for val in pass_data.bin_labels]
    
    if lev_type == "channel":
        #Limit y axis ticks to no more than 22 labels
        if len(pass_data.bin_labels) > 22:
            num_bins = len(pass_data.bin_labels)
            step = num_bins/20
            y_ax = np.arange(step,num_bins+step,step)
            labels = [f"{float(val):g}" for val in y_ax]
        ax.set_ylabel("Channel")
        ax.set_title(f"{title_base} vs Channel",  fontweight = "bold", fontsize = 10)
    
    ax.set_yticks(y_ax)
    ax.set_yticklabels(labels)

    
    if lev_type == "pressure":               
        ax.set_ylabel("Pressure (hPa)")
        ax.set_title(f"{title_base} vs Pressure",  fontweight = "bold", fontsize = 10)
        ax.invert_yaxis() 

    #ax.grid(True, which="major", linestyle="--", alpha=0.5)
    ax.grid(False)
    ax.axvline(0, color='grey', linestyle='-', linewidth=1, alpha=0.7)
    ax.legend()