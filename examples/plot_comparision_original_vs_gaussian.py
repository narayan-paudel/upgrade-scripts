# !/usr/bin/env python
import glob
from subprocess import run

import numpy as np
import scipy.stats as stats
from scipy.optimize import curve_fit

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from transit_time_dependence_plots import (extract_json, extract_json_tts_filter, extract_json_min_tts_filter, extract_json_tts_chi2_filter,plot_single_transit_time_histogram,
                                           prod_id_to_icm_id,extract_channel,extract_fit_params)

from refit_bad_tt_fits import merge_bins_reduceat
from transit_time_fit_functions import gaussian


from transit_time_file_paths import (geometry_files,mdom_tt_dir,
                                     run_picks_json,refit_json,
                                     empty_meas_json,transit_time_file)

from plot_transit_time_single_gaussian import extract_json_site, plot_transit_time_histogram,plot_transit_time_spread_histogram,plot_rse_histogram

import json

from pathlib import Path
home = str(Path.home())

plt.rcParams["font.family"] = "serif"
plt.rcParams["mathtext.fontset"] = "dejavuserif"
plt.rcParams.update({'font.size': 10})



# colorsCustom = ['#8dd3c7','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69']
colorsCustom = ['#8dd3c7','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f','#1f78b4','#33a02c','#e31a1c','#a6cee3','#b2df8a','#fb9a99','#fdbf6f','#ff7f00','#cab2d6','#ffff99','#6a3d9a','#b15928','#1b9e77','#d95f02','#7570b3','#e7298a','#66a61e','#e6ab02','#a6761d','#666666','#1f78b4']

def extract_json_site_difference(transit_time_file_original,transit_time_file_refit,site_str,obj_key,filter_non_zero) -> list:
    '''
    Reads the json file with the list of DOMs and transit time measurements and returns a list of transit times
    and other data values
    for chi2, object key : "chi2"
    for transit time, object key:"mu"

    '''
    data_values = []    
    with open(transit_time_file_original, 'r') as f:
        data_original = json.load(f)
    with open(transit_time_file_refit, 'r') as f:
        data_refit = json.load(f)
    for mdom, tt_data in data_original.items():
        if site_str in mdom:
            print(f"Processing {mdom}...")
            tt_data_refit = data_refit[mdom]
            # print(f"tt_data_refit: {tt_data_refit}")
            # print(f"tt_data: {tt_data}")
            for ichannel in tt_data["transit_times"]:
                print(tt_data["transit_times"][ichannel])

                for itt,itt_refit in zip(tt_data["transit_times"][ichannel], tt_data_refit["transit_times"][ichannel]):
                    if len(itt) > 0:
                            if filter_non_zero:
                                if abs(itt["mu"]) > 0:
                                    data_values.append(itt_refit[obj_key]-itt[obj_key])
                            else:
                                data_values.append(itt_refit[obj_key]-itt[obj_key])
    return data_values


def plot_transit_time_diff_histogram(transit_times_diff, plot_name,bins=200,xlim=[45,65],no_component=None) -> None:
    fig = plt.figure(figsize=(8,5))
    gs = gridspec.GridSpec(nrows=1,ncols=1)
    ax = fig.add_subplot(gs[0])
    ax.hist(transit_times_diff, bins=bins,histtype='step',color=colorsCustom[0],linewidth=1.5 ,label=r'Transit Time Difference', alpha=1)
    ax.set_xlabel(r"Gaussian refit - Database [ns]", fontsize=22)
    ax.set_ylabel(r"count", fontsize=22)
    # ax.set_yscale('log')
    # ax.text(0.95, 0.75, fr"Combined tt: {np.mean(transit_times_diff):.2f}"+r"$\pm$" + fr" {np.std(transit_times_diff):.2f}  ns", transform=ax.transAxes, ha='right', va='top')
    ax.text(0.95, 0.75, fr"Combined tt: {np.mean(transit_times_diff):.2f} ns", transform=ax.transAxes, ha='right', va='top')
    ax.grid(True,alpha=0.6)
    ax.set_xlim(xlim[0],xlim[1])
    ax.legend(fontsize=12,ncols=1)
    plt.savefig(plot_name+".png",transparent=False,bbox_inches='tight')
    plt.savefig(plot_name+".pdf",transparent=False,bbox_inches='tight')
    plt.close()

def plot_transit_time_spread_diff_histogram(transit_times_spread_diff, plot_name,bins=200,xlim=[0,1],no_component=None) -> None:
    fig = plt.figure(figsize=(8,5))
    gs = gridspec.GridSpec(nrows=1,ncols=1)
    ax = fig.add_subplot(gs[0])
    ax.hist(transit_times_spread_diff, bins=bins,histtype='step',color=colorsCustom[2],linewidth=1.5 ,label=r'Combined tts', alpha=1)
    ax.tick_params(axis='both',which='both', direction='in', labelsize=22)
    ax.set_xlabel(r"Gaussian refit - Database [ns]", fontsize=22)
    ax.set_ylabel(r"count", fontsize=22)
    # ax.set_yscale('log')
    ax.text(0.95, 0.75, fr"Combined tts: {np.mean(transit_times_spread_diff):.2f} ns", transform=ax.transAxes, ha='right', va='top')
    # ax.text(0.95, 0.75, fr"Combined tts: {np.mean(transit_times_spread_diff):.2f}"+r"$\pm$" + fr" {np.std(transit_times_spread_diff):.2f}  ns", transform=ax.transAxes, ha='right', va='top')
    ax.grid(True,alpha=0.6)
    ax.set_xlim(xlim[0],xlim[1])
    ax.legend(fontsize=12,ncols=1)
    plt.savefig(plot_name+".png",transparent=False,bbox_inches='tight')
    plt.savefig(plot_name+".pdf",transparent=False,bbox_inches='tight')
    # plt.show()
    plt.close()




def main() -> None:
    C_msu = 23.9 #ns
    C_desy = 25.5 #ns
    plotFolder: str = home+"/research_ua/icecube/Upgrade/timing_calibration/plots/mdom_transit"
    transit_times_single_per_pmt_file = home+"/research_ua/icecube/upgrade/timing_calibration/scripts/json_data/mdom_transit_time_single_pick.json"
    transit_times_single_gaussian_file = home+"/research_ua/icecube/upgrade/timing_calibration/scripts/json_data/mdom_transit_time_gaussian_refit.json"
    # transit_times = extract_json(transit_time_file,obj_key="mu",filter_non_zero=False)
    # transit_times_single_per_pmt = extract_json_unique_tt(transit_time_file,run_picks_json,refit_json,empty_meas_json,obj_key="mu",filter_non_zero=True)
    transit_times_msu_diff = extract_json_site_difference(transit_times_single_per_pmt_file,transit_times_single_gaussian_file,site_str="_M",obj_key="b",filter_non_zero=False)
    transit_times_desy_diff = extract_json_site_difference(transit_times_single_per_pmt_file,transit_times_single_gaussian_file,site_str="_D",obj_key="b",filter_non_zero=False)
    transit_times_spread_msu_diff = extract_json_site_difference(transit_times_single_per_pmt_file,transit_times_single_gaussian_file,site_str="_M",obj_key="c",filter_non_zero=False)
    transit_times_spread_desy_diff = extract_json_site_difference(transit_times_single_per_pmt_file,transit_times_single_gaussian_file,site_str="_D",obj_key="c",filter_non_zero=False)
    # print(transit_times_single_per_pmt)
    #####################################
    #############plot histogram##########
    transit_times_diff = transit_times_msu_diff+transit_times_desy_diff
    transit_times_spread_diff = transit_times_spread_msu_diff+transit_times_spread_desy_diff
    plot_transit_time_diff_histogram(transit_times_diff, plotFolder+"/transit_time_gaussian_refit_diff",bins=np.linspace(-10,10,201),xlim=[-10,10],no_component=None)
    plot_transit_time_spread_diff_histogram(transit_times_spread_diff,plotFolder+"/transit_time_spread_gaussian_refit_diff",bins=np.linspace(-10,10,201),xlim=[-10,10],no_component=None)

if __name__ == "__main__":
    main()