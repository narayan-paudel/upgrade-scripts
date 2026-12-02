
import os
import glob
import re

import numpy as np
import scipy.stats as stats
from scipy.optimize import curve_fit


import json

from pathlib import Path
home = str(Path.home())

def get_device_list(string,device,geometry_files):
    device_list = []
    for ifile in geometry_files:
        if string in ifile:
            with open(ifile, 'r') as f:
                data = json.load(f)
            for idev in data[0]["devices"]:
                if device in idev["production_id"]:
                    device_list.append(idev["production_id"])
    return device_list


def get_mdom_production_id(mdom_path_name):
    '''
    extract production id from mdom path name
    '''
    return mdom_path_name.split("/")[-1].split("_")[0]+"_"+mdom_path_name.split("/")[-1].split("_")[1]


def get_mDOM_missing_channels(mdom_list,geometry_files):
    '''
    gets mean and variance from json file in the given list of files.
    '''
    mdom_dict = {}
    for imdom in mdom_list[:]:
        mdom_name = imdom.split("/")[-1]
        mdom_name = mdom_name.split("_")[0]+"_"+mdom_name.split("_")[1]
        icm_id = prod_id_to_icm_id(mdom_name,geometry_files)
        ifiles = sorted(glob.glob(imdom+"/m*_pmt_*.json"))
        PMT_list = [re.search(r"(DM\d+)", ifilename).group(1) for ifilename in ifiles]
        PMT_list = list(set(PMT_list))
        pmt_dict = {}
        pmt_dict_new = {}
        channel_list = []
        for ipmt in PMT_list:
            ifiles_this_pmt = sorted(glob.glob(imdom+f"/m*_pmt_{ipmt}*.json"))
            mu_list = []
            sigma_list = []
            hv_list = []
            tt_info_map = []
            for ifile in ifiles_this_pmt:
                mu,sigma,a,b,c,chi2,ihv = extract_fit_params(ifile)
                itemp = extract_temperature(ifile)
                channel = extract_channel(ifile)
                channel_list.append(channel)
                hv_list.append(ihv)
                run_number = extract_run_number(ifile)
                tt_info = {"run_number": run_number, "mu": mu, "sigma": sigma, "chi2": chi2,"applied HV": ihv, "temperature": itemp}
                tt_info_map.append(tt_info)
                mu_list.append(mu)
                sigma_list.append(sigma)
            pmt_dict[f"channel_{channel}"] = [mu_list,hv_list]
            pmt_dict_new[f"channel_{channel}"] = tt_info_map
        channel_list = list(set(channel_list))
        if len(channel_list)<24:
            missing_channels = [f"channel_{i}" for i in range(0,24) if i not in channel_list]
            print(f"S{get_string_number(mdom_name,geometry_files)} {mdom_name} ({prod_id_to_icm_id(mdom_name,geometry_files)}) {missing_channels[0]}")
        channels = [f"channel_{i}" for i in range(0,24)]
        pmt_dict_ordered = {channel: pmt_dict_new.get(channel, np.nan) for channel in channels}
        mdom_dict[mdom_name] = {"icm_id": icm_id, "transit_times": pmt_dict_ordered}
    return mdom_dict


def extract_transit_time(mdom_list,geometry_files):
    '''
    gets mean and variance from json file in the given list of files.
    '''
    mdom_dict = {}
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
            mu_list = []
            sigma_list = []
            hv_list = []
            tt_info_map = []
            for ifile in ifiles_this_channel:
                mu,sigma,a,b,c,chi2,ihv = extract_fit_params(ifile)
                itemp = extract_temperature(ifile)
                channel = extract_channel(ifile)
                hv_list.append(ihv)
                run_number = extract_run_number(ifile)
                tt_info = {"run_number": run_number, "mu": mu, "sigma": sigma,"a": a, "b": b, "c": c, "chi2": chi2,"applied HV": ihv, "temperature": itemp}
                tt_info_map.append(tt_info)
                mu_list.append(mu)
                sigma_list.append(sigma)
            channel_dict_new[f"channel_{channel}"] = tt_info_map
        channels = [f"channel_{i}" for i in range(0,24)]
        channel_dict_ordered = {channel: channel_dict_new.get(channel, []) for channel in channels}
        mdom_dict[mdom_name] = {"icm_id": icm_id, "transit_times": channel_dict_ordered}
    return mdom_dict   


def prod_id_to_icm_id(prod_id,geometry_files):
    '''
    production id
    '''
    icm_id_list = []
    for ifile in geometry_files:
        with open(ifile, 'r') as f:
            data = json.load(f)
        for idev in data[0]["devices"]:
            if idev["production_id"] == prod_id:
                icm_id_list.append(idev["icm_id"])
    if len(icm_id_list)>1:
        print(f"more than one icm id found for prod id {prod_id} {icm_id_list}")
    return icm_id_list[0]

def icm_id_to_prod_id(icm_id,geometry_files):
    '''
    production id
    '''
    prod_id_list = []
    for ifile in geometry_files:
        with open(ifile, 'r') as f:
            data = json.load(f)
        for idev in data[0]["devices"]:
            if idev["icm_id"] == icm_id:
                prod_id_list.append(idev["production_id"])
    if len(prod_id_list)>1:
        print(f"more than one prod id found for icm id {icm_id} {prod_id_list}")
    return prod_id_list[0]

def get_icm_id_from_pos(string,position,geometry_files):
    '''
    production id
    '''
    icm_id_list = []
    for ifile in geometry_files:
        with open(ifile, 'r') as f:
            data = json.load(f)
        for idev in data[0]["devices"]:
            if int(data[0]["id"]) == int(string) and int(idev["position"]) == int(position):
                icm_id_list.append(idev["icm_id"])
    if len(icm_id_list)>1:
        print(f"more than one icm id found for string {string} position {position}")
    return icm_id_list[0]

def get_string_number(prod_id,geometry_files):
    string_list = []
    for ifile in geometry_files:
        with open(ifile, 'r') as f:
            data = json.load(f)
        string_number = data[0]["id"]
        for idev in data[0]["devices"]:
            if idev["production_id"] == prod_id:
                string_list.append(string_number)
    if len(string_list)>1:
        print(f"more than one string number found for prod id {prod_id} {string_list}")
    return string_list[0]



def check_meas_site(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    return data['meas_site']

def extract_run_number(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    return data['run_number']

def extract_channel(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)

    channel_dict = {"mb channel":np.nan}
    device_uid = data["device_uid"]
    pmt = data['subdevice_uid'].split('_')[-1]
    channel = data["meas_data"][2]["value"]
    channel_dict["mb channel"] = channel
    for j,ielt in enumerate(data["meas_data"][1:]):
        channel_dict[ielt["label"]] = ielt["value"]
    return channel_dict["mb channel"]
 

def extract_temperature(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    return data["meas_data"][0]["temperature"]

def extract_HV(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    hv = -100
    if data["meas_data"][1]["label"] == "applied HV":
        hv = data["meas_data"][1]["value"]
    else:
        print(f"{data["meas_data"][1]["label"]} is not applied HV")
    return hv

def get_chi2(json_file):
    '''
    extract chi2 value for goodness of fit
    '''
    with open(json_file, 'r') as f:
        data = json.load(f)
    y_values = data["meas_data"][0]['y_values']
    fit_y_values = data["meas_data"][0]["fit_y_values"]
    chi2,pvalue = stats.chisquare(y_values,fit_y_values,ddof=3,sum_check=True)
    return chi2,pvalue

def extract_fit_params(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    y_values = data["meas_data"][0]['y_values']
    param_dict = {"Transit time":np.nan,"Transit time spread":np.nan,"a":np.nan,"b":np.nan,"c":np.nan,"chi2":np.nan,"applied HV":np.nan}
    for j,ielt in enumerate(data["meas_data"][1:]):
        param_dict[ielt["label"]] = ielt["value"]

    return param_dict["Transit time"], param_dict["Transit time spread"],param_dict["a"]\
        ,param_dict["b"],param_dict["c"],param_dict["chi2"],param_dict["applied HV"] 

def get_transit_time_dict(mdom_list,geometry_files):
    mdom_dict = extract_transit_time(mdom_list,geometry_files)
    tt_json_filename = "/Users/epaudel/research_ua/icecube/upgrade/timing_calibration/scripts/mdom_transit_time.json"
    with open(tt_json_filename, 'w') as f:
        json.dump(mdom_dict, f, indent=4)
    print(f"Transit time dict saved to {tt_json_filename}")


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

    deployed_mdom_missing_tt = [imdom for imdom in deployed_device_list if imdom not in [get_mdom_production_id(idom) for idom in combined_mdom_list]]
    deployed_mdom_missing_tt_icm_id = [prod_id_to_icm_id(imdom,geometry_files) for imdom in deployed_mdom_missing_tt]

    print(f"deployed mDOMs missing transit time measurement {len(deployed_mdom_missing_tt)} {deployed_mdom_missing_tt} {deployed_mdom_missing_tt_icm_id}")

    for prod_id, icm_id in zip(deployed_mdom_missing_tt, deployed_mdom_missing_tt_icm_id):
        print(f"{prod_id} ({icm_id})")

    print(f"FAT mDOM list of deployed mDOMs has {len(combined_mdom_list_deployed)} entries")
    get_transit_time_dict(combined_mdom_list_deployed,geometry_files) #gives all runs of transit time measurement

    get_mDOM_missing_channels(combined_mdom_list_deployed,geometry_files)
    print(f"Combined mDOM list has {len(combined_mdom_list)} entries")
    print(f"deployed mdoms {len(deployed_device_list)} {len(combined_mdom_list)} {len([get_mdom_production_id(imdom) for imdom in combined_mdom_list if get_mdom_production_id(imdom) in deployed_device_list])}")

    missing_FAT_entries = [imdom for imdom in deployed_device_list if get_mdom_production_id(imdom) not in [get_mdom_production_id(idom) for idom in combined_mdom_list]]
    print(f"missing FAT entries {len(missing_FAT_entries)} {missing_FAT_entries}")



if __name__ == "__main__":
    main()
