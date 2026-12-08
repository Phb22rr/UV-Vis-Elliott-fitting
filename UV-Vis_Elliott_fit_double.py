import numpy as np
from pathlib import Path
import re
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from scipy.special import erf
import sys
import argparse

#stuff for the auto change of parameters
default_EG = 1
default_EB = 10 * 10 ** -3
default_sigma = 0.05
default_scale_factor = 0.03
default_fit_range_min = 1.6
default_fit_range_max = 2.0
parser = argparse.ArgumentParser(description="Input initial parameters for fit.")
parser.add_argument("--Directory", type=str, default=None, help="Directory Maybe try with or without the ''appostrophie thingies(that is not how you spell apostrophe)''")
parser.add_argument("--BandGap1", type=float, default=default_EG, help=f"Band Gap (default: {default_EG}eV)")
parser.add_argument("--BindingEnergy1", type=float, default=default_EB, help=f"Exciton Binding Energy (default: {default_EB})")
parser.add_argument("--sigma1", type=float, default=default_sigma, help=f"Smoothing factor (default: {default_sigma})")
parser.add_argument("--scale_factor1", type=float, default=default_scale_factor, help=f"Scale Factor (default: {default_scale_factor})")
parser.add_argument("--BandGap2", type=float, default=default_EG, help=f"Band Gap (default: {default_EG}eV)")
parser.add_argument("--BindingEnergy2", type=float, default=default_EB, help=f"Exciton Binding Energy (default: {default_EB})")
parser.add_argument("--sigma2", type=float, default=default_sigma, help=f"Smoothing factor (default: {default_sigma})")
parser.add_argument("--scale_factor2", type=float, default=default_scale_factor, help=f"Scale Factor (default: {default_scale_factor})")
parser.add_argument("--FitRangeMin", type=float, default=default_fit_range_min, help=f"Elliott fit min starting point (default 1.6eV)")
parser.add_argument("--FitRangeMax", type=float, default=default_fit_range_max, help=f"Elliott fit max end point (default 2.0eV)")
parser.add_argument("--perovskite", type=str, default=None, help=f"Optional perovskite identifier. Default is None.")

c0 = 299792458
h = 6.62606957 * (10 ** -34)
e = 1.602176565 * (10 ** -19)

def the_exiton_bit(x, A, E_G, E_B, sigma):
    first_bit = A/ np.where(x == 0, np.inf, x)

    whole_summation_term = np.zeros_like(x, dtype=float)
    for n in range(1, 10):
        #dirac delta funciton
        prefactor = 1/(np.sqrt(2*np.pi*sigma**2))
        centre = E_G - (E_B/(n**2))
        exponential = np.exp(-((x-centre)**2)/(2*sigma**2))
        dirac_delta = prefactor * exponential

        #other elliot equation inside of the sumamtion
        summation_bit_pre_dirac_delta = (4* np.pi * (E_B**(3/2)))/(n**3)
        summation_term = summation_bit_pre_dirac_delta * dirac_delta

        whole_summation_term += summation_term
    return whole_summation_term * first_bit


def general_bit(x, A, E_G, E_B, sigma):
  first_bit = A / np.where(x == 0, np.inf, x)
  delta = x - E_G

  broadened_step = 0.5 * (1.0 + erf(delta / (np.sqrt(2.0) * sigma)))
  smooth_delta = np.sqrt(delta**2 + (0.5 * sigma) ** 2)

  wierd_bit = 2 * np.pi * np.sqrt(E_B / smooth_delta)
  bit_pre_JDoS = wierd_bit / (1 - np.exp(-wierd_bit))

  JDoS = np.sqrt(smooth_delta) * broadened_step
  JDoS_term = JDoS * bit_pre_JDoS
  return first_bit * JDoS_term

def ElliottDouble(x, A1, E_G1, E_B1, sigma1, A2, E_G2, E_B2, sigma2):
    exciton1 = the_exiton_bit(x, A1, E_G1, E_B1, sigma1)
    exciton2 = the_exiton_bit(x, A2, E_G2, E_B2, sigma2)

    continuous1 = general_bit(x, A1, E_G1, E_B1, sigma1)
    continuous2 = general_bit(x, A2, E_G2, E_B2, sigma2)

    return exciton1 + continuous1 + exciton2 + continuous2


def questionable_choice(input_name, value):
    if input_name == "A0":
        default_value = default_scale_factor
    elif input_name == "EG0":
        default_value = default_EG
    elif input_name == "sigma0":
        default_value = default_sigma
    elif input_name == "EB0":
        default_value = default_EB
    elif input_name == "Fit_Range_Min":
        default_value = default_fit_range_min
    elif input_name == "Fit_Range_Max":
        default_value = default_fit_range_max
    else:
        print("Invalid input_name")

    if value == default_value:
        I_Dont_Know = input(f"Are you sure you want to run the default {input_name} of {default_value}? It probably won't fit. Input 'y' to continue or the new value:  ")

        if I_Dont_Know != "y":
            I_Dont_Know = float(I_Dont_Know)
            print(f"Initial Parameter updated, data-type is {type(I_Dont_Know)}.")
            return I_Dont_Know
        else:
            I_Dont_Know = None
            return I_Dont_Know
    else:
        I_Dont_Know = None
        return I_Dont_Know
    
dictionary = {}
#directory = Path(f"D:\\University\\code\\UV-Vis Data\\Second_set")

#if for some reason you never put the directory up there earlier:
fhfhf = parser.parse_args().Directory
if fhfhf == None:
    fhfhf = input("Insert the directory here(DO NOT INCLUDE "" AROUND YOUR PATH!!!!):") #sorry about the bad name, I ran out of good name ideas
directory = Path(fr"{fhfhf}")

#initial fit guesses
A01 = parser.parse_args().scale_factor1
#B0 = 13.0932
EG01 = parser.parse_args().BandGap1
EB01 = parser.parse_args().BindingEnergy1
sigma01 = parser.parse_args().sigma1
A02 = parser.parse_args().scale_factor2
#B0 = 13.0932
EG02 = parser.parse_args().BandGap2
EB02 = parser.parse_args().BindingEnergy2
sigma02 = parser.parse_args().sigma2
Range_min = parser.parse_args().FitRangeMin
Range_max = parser.parse_args().FitRangeMax

perovskite = fr"{parser.parse_args().perovskite}"
#print(perovskite)

#Range_string = parser.parse_args().FitRange
#Range_min = Range_string.split("->")[0].strip() # remove everything after the "-" in the item called "short_key"
#Range_max = Range_string.split("->")[1].strip()

updated_A0 = questionable_choice("A0", A01)
if updated_A0 != None:
    A01 = updated_A0
updated_EG0 = questionable_choice("EG0", EG01)
if updated_EG0 != None:
    EG01 = updated_EG0
updated_EB0 = questionable_choice("EB0", EB01)
if updated_EB0 != None:
    EB01 = updated_EB0
updated_sigma0 = questionable_choice("sigma0", sigma01)
if updated_sigma0 != None:
    sigma01 = updated_sigma0
updated_A0 = questionable_choice("A0", A02)
if updated_A0 != None:
    A02 = updated_A0
updated_EG0 = questionable_choice("EG0", EG02)
if updated_EG0 != None:
    EG02 = updated_EG0
updated_EB0 = questionable_choice("EB0", EB02)
if updated_EB0 != None:
    EB02 = updated_EB0
updated_sigma0 = questionable_choice("sigma0", sigma02)
if updated_sigma0 != None:
    sigma02 = updated_sigma0
updated_Range_min = questionable_choice("Fit_Range_Min", Range_min)
if updated_Range_min != None:
    Range_min = updated_Range_min
updated_Range_max = questionable_choice("Fit_Range_Max", Range_max)
if updated_Range_max != None:
    Range_max = updated_Range_max

#fr"X:\ramadan_group\FTIR Spectrometer\Data\Richard R\Third_samples"

naming_system = re.compile(fr"(.+).0.dpt")
for file in directory.glob("*.0.dpt"):
    name = naming_system.match(file.name).group(1)
    # Read tab-separated values directly with no header
    df = pd.read_csv(file, sep="\t", header=None, names=["wavenumber", "absorption"], dtype=float)
    dictionary[name] = df

dictionary_plot = {}
for key, df in dictionary.items():
    # Direct unit conversion: E (eV) = h * c * wavenumber (in m^-1) / e
    wavenumber_m = df["wavenumber"].to_numpy() * 100.0
    x_eV = (h * c0 * wavenumber_m) / e
    x_nm = (h * c0 / x_eV) * (10 ** 9)
    y_abs = df["absorption"].to_numpy()
    
    # Sort by energy ascending (wavenumbers are often saved high-to-low)
    sort_idx = np.argsort(x_eV)
    dictionary_plot[f"{key}_x"] = x_eV[sort_idx]
    dictionary_plot[f"{key}_x_nm"] = x_nm[sort_idx]
    dictionary_plot[f"{key}_y"] = y_abs[sort_idx]
#for key, df in dictionary.items():
#    print(key)
#    x_cm_minus1_list = []
#    y_list = []
#    for i in dictionary[f"{key}"]:
#        x_cm_minus1, y = zip(*(item.split("\t") for item in dictionary[f"{key}"][i]))
#        x_cm_minus1_list.append(x_cm_minus1)
#        y_list.append(float(y))
#    print(len(x_cm_minus1))
#    x_cm = []
#    for i in x_cm_minus1:
#        x_cm.append(float(1)/float(i))
#    x_m = np.array(x_cm) / 100
#    #x_nm = x_m * (10 ** 9)
#    x_J = h * c0 / x_m
#    x_eV = x_J / e
#
#    dictionary_plot.update({f"{key}_x": x_eV, f"{key}_y":np.array(y)})
#print(dictionary_plot.keys())

param_dict = {"key": [],
              "Bandgap1": [],
              "Bandgap Error1": [],
              "Binding Energy1": [],
              "Binding Energy Error1": [],
              "Sigma1": [],
              "Sigma Error1": [],
              "Scale Factor1": [],
              "Scale Factor Error1": [],
              "Bandgap2": [],
              "Bandgap Error2": [],
              "Binding Energy2": [],
              "Binding Energy Error2": [],
              "Sigma2": [],
              "Sigma Error2": [],
              "Scale Factor2": [],
              "Scale Factor Error2": []}
for key in dictionary.keys():
    #print(dictionary_plot[f"{key}_x"])
    #print(dictionary_plot[f"{key}_y"])

    x_preCut = np.asarray(dictionary_plot[f"{key}_x"])
    x_nm_preCut = np.asarray(dictionary_plot[f"{key}_x_nm"])
    y_preCut = np.asarray(dictionary_plot[f"{key}_y"])

    #print(x_preCut)

    x = []
    x_nm_cut = []
    y = []
    for index, val in enumerate(x_preCut):
        if val < Range_max and val > Range_min: #2 and 1.6
            x.append(val)
            x_nm_cut.append(x_nm_preCut[index])
            y.append(y_preCut[index])

    x = np.array(x)
    x_nm_cut = np.array(x_nm_cut)
    y = np.array(y)

    ymin = np.min(y)
    y = y - ymin

    p0 = [A01, EG01, EB01, sigma01, 
          A02, EG02, EB02, sigma02]
    bounds = ([0, 1, 0, 0.0000001, 0, 1, 0, 0.0000001], 
              [9, 3, 1, 1.0000000, 9, 3, 1, 1.0000000])

    params, covariance = curve_fit(ElliottDouble, x, y, maxfev=100000, p0 = p0, bounds = bounds)

    # Uncertainties (1σ standard deviations)
    #(A_err, E_G_err, E_B_err, test_err) = np.sqrt(np.diag(covariance))
    #A, E_G, E_B, test = params
    (A1_err, E_G1_err, E_B1_err, sigma1_err, A2_err, E_G2_err, E_B2_err, sigma2_err) = np.sqrt(np.diag(covariance))
    A1, E_G1, E_B1, sigma1, A2, E_G2, E_B2, sigma2 = params

    param_dict["key"].append(key)
    param_dict["Bandgap1"].append(E_G1)
    param_dict["Bandgap Error1"].append(E_G1_err)
    param_dict["Binding Energy1"].append(E_B1)
    param_dict["Binding Energy Error1"].append(E_B1_err)
    param_dict["Sigma1"].append(sigma1)
    param_dict["Sigma Error1"].append(sigma1_err)
    param_dict["Scale Factor1"].append(A1)
    param_dict["Scale Factor Error1"].append(A1_err)

    param_dict["Bandgap2"].append(E_G2)
    param_dict["Bandgap Error2"].append(E_G2_err)
    param_dict["Binding Energy2"].append(E_B2)
    param_dict["Binding Energy Error2"].append(E_B2_err)
    param_dict["Sigma2"].append(sigma2)
    param_dict["Sigma Error2"].append(sigma2_err)
    param_dict["Scale Factor2"].append(A2)
    param_dict["Scale Factor Error2"].append(A2_err)

    #print(*params)

    plt.figure()
    plt.scatter(x, y, s=10)
    plt.plot(x, ElliottDouble(x, *params), color="red", label="Elliott Fit")
    plt.plot(x, the_exiton_bit(x, A1, E_G1, E_B1, sigma1), label="Exciton part 1")
    plt.plot(x, general_bit(x, A1, E_G1, E_B1, sigma1), label="Continuos part1")
    plt.plot(x, the_exiton_bit(x, A2, E_G2, E_B2, sigma2), label="Exciton part 2")
    plt.plot(x, general_bit(x, A2, E_G2, E_B2, sigma2), label="Continuos part2")
    #FA$_{{0.83}}$Cs$_{{0.17}}$Pb(I$_{{0.6}}$Br$_{{0.4}}$)$_{3}$
    if perovskite != None:
        plt.title(fr"{perovskite}: (E$_g$ = {E_G1:.3f} & {E_G2:.3f} eV, E$_b$ = {E_B1*1000:.1f} & {E_B2*1000:.1f} meV)")
    else:
        plt.title(fr"{key}: (E$_g$ = {E_G1:.3f} & {E_G2:.3f} eV, E$_b$ = {E_B1*1000:.1f} & {E_B2*1000:.1f} meV)")
    plt.xlabel("Photon Energy (eV)")
    plt.ylabel(f"Absorption (O.D) - {ymin} O.D.")
    plt.legend()
    plt.tick_params(axis='both' , direction='in', which='both')

    if perovskite == None:
        plt.savefig(fr"Elliott fit {key}.jpeg")
        plt.savefig(fr"{fhfhf}\Elliott fit {key}.jpeg")
    else:
        plt.savefig(fr"Elliott fit {key} {perovskite}.jpeg")
        plt.savefig(fr"{fhfhf}\Elliott fit {key} {perovskite}.jpeg")
    plt.show()

#print all plots on top of one another. 
for key in dictionary.keys():
    x_preCut = np.asarray(dictionary_plot[f"{key}_x"])
    x_nm_preCut = np.asarray(dictionary_plot[f"{key}_x_nm"])
    y_preCut = np.asarray(dictionary_plot[f"{key}_y"])

    #print(x_preCut)

    x = []
    x_nm_cut = []
    y = []
    for index, val in enumerate(x_preCut):
        if val < Range_max and val > Range_min: #2 and 1.6
            x.append(val)
            x_nm_cut.append(x_nm_preCut[index])
            y.append(y_preCut[index])

    x = np.array(x)
    x_nm_cut = np.array(x_nm_cut)
    y = np.array(y)

    #ymin = np.min(y)
    #y = y - ymin

    plt.plot(x, y, label=f"{key}")
plt.xlabel("Energy (eV)")
plt.ylabel("Absorbance (O.D.)")
#plt.legend()
plt.tick_params(axis='both', direction='in', which='both')
if perovskite == None:
    plt.title("All Plots Combined")
    plt.savefig(fr"Combined Plots.jpeg")
    plt.savefig(fr"{fhfhf}\Combined Plots.jpeg")
else:
    plt.title(fr"All Plots Combined {perovskite}")
    plt.savefig(fr"Combined Plots {perovskite}.jpeg")
    plt.savefig(fr"{fhfhf}\Combined Plots {perovskite}.jpeg")
plt.show()

#save the param data
#for key in param_dict.keys():
    #print(key, len(param_dict[key]))
df = pd.DataFrame(data=param_dict)
df.to_csv(fr"{fhfhf}\UV-Vis data", index=False)
df.to_csv(fr"UV-Vis data", index = False)