import os
import glob
import re

import numpy as np
import scipy.stats as stats
from scipy.optimize import curve_fit


import json

from pathlib import Path
home = str(Path.home())

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

from transit_time_datasets import *
from fit_gaussian_hist import *

plt.rcParams["font.family"] = "serif"
plt.rcParams["mathtext.fontset"] = "dejavuserif"
plt.rcParams.update({'font.size': 10})


# colorsCustom = ['#8dd3c7','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69']
colorsCustom = ['#8dd3c7','#bebada','#fb8072','#80b1d3','#fdb462','#b3de69','#fccde5','#d9d9d9','#bc80bd','#ccebc5','#ffed6f','#1f78b4','#33a02c','#e31a1c','#a6cee3','#b2df8a','#fb9a99','#fdbf6f','#ff7f00','#cab2d6','#ffff99','#6a3d9a','#b15928','#1b9e77','#d95f02','#7570b3','#e7298a','#66a61e','#e6ab02','#a6761d','#666666','#1f78b4']



def file_count_histogram(n_files_list,bins=10):
    fig = plt.figure(figsize=(8,5))
    gs = gridspec.GridSpec(nrows=1,ncols=1)
    ax = fig.add_subplot(gs[0])
    ax.hist(n_files_list, bins=bins,histtype='step',color=colorsCustom[2],linewidth=1.5 ,label=r'FAT tt meas', alpha=1)
    ax.tick_params(axis='both',which='both', direction='in', labelsize=22)
    ax.set_xlabel(r"no of measurements", fontsize=22)
    ax.set_ylabel(r"count", fontsize=22)
    ax.set_yscale('log')
    ax.grid(True,alpha=0.6)
    ax.legend(fontsize=12,ncols=1)
    plot_name = f"/Users/epaudel/research_ua/icecube/upgrade/timing_calibration/plots/rerepeat_measurements"
    plt.savefig(f"{plot_name}.png",transparent=False,bbox_inches='tight')
    plt.savefig(f"{plot_name}.png",transparent=False,bbox_inches='tight')
    # plt.savefig(plot_name+".pdf",transparent=False,bbox_inches='tight')
    plt.close()

def single_run_files(mdom_list,geometry_files):
    '''
    gets mean and variance from json file in the given list of files.
    '''
    mdom_dict = {}
    n_files_list = []
    single_files_list = []

    for imdom in mdom_list[:]:
        mdom_name = imdom.split("/")[-1]
        mdom_name = mdom_name.split("_")[0]+"_"+mdom_name.split("_")[1]
        icm_id = prod_id_to_icm_id(mdom_name,geometry_files)
        ifiles = sorted(glob.glob(imdom+"/m*_pmt_*.json"))
        channel_list = [re.search(r"(ch_\d+)", ifilename).group(1) for ifilename in ifiles]
        channel_list = list(set(channel_list))
        channel_dict_new = {}
        for ichannel in channel_list:
            ifiles_this_channel = sorted(glob.glob(imdom+f"/m*_{ichannel}_*.json"))
            n_files_list.append(len(ifiles_this_channel))
            if len(ifiles_this_channel)==1:
                single_files_list.extend(ifiles_this_channel)
    file_count_histogram(n_files_list,bins=np.linspace(0,20,41))
    print(f"{len(single_files_list)} PMTs have single tt measurements")
    return single_files_list






def main():
    plotFolder = home+"/research_ua/icecube/Upgrade/timing_calibration/plots/mdom_transit"
    mdom_list = [f.path for f in os.scandir(home+"/research_ua/icecube/upgrade/timing_calibration/data/mdom_transit/") if f.is_dir()][:]
    mdom_list_desy = []
    mdom_list_desy_dvt = []
    mdom_list_msu = []
    for ifile in mdom_list:
        if ifile.split("/")[-1].split("_")[1][0]=="M":
            mdom_list_msu.append(ifile)
        elif "DVT" in ifile.split("/")[-1].split("_")[1]:
            mdom_list_desy_dvt.append(ifile)
        else:
            mdom_list_desy.append(ifile)

    mdom_names = [istr.split("/")[-1] for istr in mdom_list]

    upgrade_commissioning_scripts = home+"/research_ua/icecube/software/upgrade_commissioning_scripts/"

    geometry_files = sorted(glob.glob(upgrade_commissioning_scripts+"/geometry/string_*geometry*.json"))

    string_list = ["87","88","89","90","91","92"]

    deployed_device_list = get_device_list("87","mDOM",geometry_files) + get_device_list("88","mDOM",geometry_files) + get_device_list("89","mDOM",geometry_files) + get_device_list("90","mDOM",geometry_files) + get_device_list("91","mDOM",geometry_files) + get_device_list("92","mDOM",geometry_files)

    print(f"deployed device in string 87 {len(get_device_list('87','mDOM',geometry_files))}")
    print(f"deployed device in string 88 {len(get_device_list('88','mDOM',geometry_files))}")
    print(f"deployed device in string 89 {len(get_device_list('89','mDOM',geometry_files))}")
    print(f"deployed device in string 90 {len(get_device_list('90','mDOM',geometry_files))}")
    print(f"deployed device in string 91 {len(get_device_list('91','mDOM',geometry_files))}")
    print(f"deployed device in string 92 {len(get_device_list('92','mDOM',geometry_files))}")

    print(f"deployed mDOM list {len(deployed_device_list)}")
    combined_mdom_list = mdom_list_msu + mdom_list_desy
    combined_mdom_list_deployed = [imdom for imdom in combined_mdom_list if get_mdom_production_id(imdom) in deployed_device_list]

    # get_tt_measurement_unique_per_pmt()
    single_files_list = single_run_files(combined_mdom_list_deployed,geometry_files)
    print(single_files_list[:1])
    counts, edges, xlabel, ylabel = load_histogram(single_files_list[0])
    # print(counts,edges)
    res = fit_gaussian(counts, edges, [0,100])
    print(res.minuit)
    print(f"chi2/ndof = {res.chi2:.2f}/{res.ndof}, p = {res.pvalue:.3g}")

    plot_fit(counts, edges, res, xlabel, ylabel,f"/Users/epaudel/research_ua/icecube/upgrade/timing_calibration/plots/fit_plot.png" )



if __name__ == "__main__":
    main()