import numpy as np
from pathlib import Path
import re
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
from scipy.special import erf
import sys
import argparse
import scipy

#stuff for the auto change of parameters
default_EG = 1
default_EB = 10 * 10 ** -3
default_sigma = 0.05
#default_sigma_conv = 0.05
default_scale_factor = 1
default_fit_range_min = 1.6
default_fit_range_max = 2.0
parser = argparse.ArgumentParser(description="Input initial parameters for fit.")
parser.add_argument("--Directory", type=str, default=None, help="Directory Maybe try with or without the ''appostrophie thingies(that is not how you spell apostrophe)''")
parser.add_argument("--BandGap", type=float, default=default_EG, help=f"Band Gap (default: {default_EG}eV)")
parser.add_argument("--BindingEnergy", type=float, default=default_EB, help=f"Exciton Binding Energy (default: {default_EB})")
parser.add_argument("--sigma", type=float, default=default_sigma, help=f"Smoothing factor for exciton only (default: {default_sigma})")
parser.add_argument("--sigmaconv", type=float, default=default_sigma, help=f"Smoothing factor (default: {default_sigma})")
parser.add_argument("--scale_factor", type=float, default=default_scale_factor, help=f"Scale Factor (default: {default_scale_factor})")
parser.add_argument("--FitRangeMin", type=float, default=default_fit_range_min, help=f"Elliott fit min starting point (default 1.6eV)")
parser.add_argument("--FitRangeMax", type=float, default=default_fit_range_max, help=f"Elliott fit max end point (default 2.0eV)")
parser.add_argument("--perovskite", type=str, default=None, help=f"Optional perovskite identifier. Default is None.")
#uv run D:\University\code\UV-Vis_Data\UV-Vis_Elliott_fit.py --Directory D:\University\code\UV-Vis_Data --BandGap 1.81 --BindingEnergy 0.02 --sigma 0.03 --sigmaconv 0.03 --perovskite 'FA0.83Cs0.17Pb(I0.6Br0.4)3'
c0 = 299792458
h = 6.62606957 * (10 ** -34)
e = 1.602176565 * (10 ** -19)

def exciton_bit(x, A, E_G, E_B, sigma):
    #exciton_bit_ideal
    first_bit = A/np.where(x == 0, np.inf, x)

    var = sigma**2

    blank_list = np.zeros_like(x)
    for n in np.linspace(1, 10, 10):
        pre_dirac = 4*np.pi*(E_B**(3/2))/(n**3)
        #failed attempt at pure dirac delta funciton
        #dirac_delta_list = np.zeros_like(x)
        #for index, val in enumerate(x):
        #    if val != E_G - E_B/(n**2):
        #        dirac_delta_list[index] = 0
        #    elif val == E_G - E_B/(n**2):
        #        dirac_delta_list[index] = np.inf
        #if np.sum(dirac_delta_list) == 0:
        dirac_delta = ((np.sqrt(2*np.pi*(var)))**(-1))*np.exp(-((x-(E_G-E_B/(n**2)))**2)/(2*var))
        in_summation = pre_dirac*dirac_delta

        blank_list += in_summation
    unbroadened = first_bit * blank_list
    return unbroadened

def general_bit(x, A, E_G, E_B):
    first_bit = A/ np.where(x == 0, np.inf, x)
    #first_bit = A

    #delta = np.maximum(x - E_G, 1e-6)
    delta = x-E_G
    bit_pre_JDoS = np.zeros_like(x)
    safe = delta > 0
    wierd_bit = 2*np.pi * np.sqrt(E_B/delta)
    wierd_bit = 2 * np.pi * np.sqrt(E_B/(delta[safe]))
    bit_pre_JDoS[safe] = wierd_bit / (1-np.exp(-wierd_bit))

    #JDoS bit
    JDoS = np.zeros_like(x)
    JDoS[safe] = np.sqrt(delta[safe])
    JDoS_term = JDoS * bit_pre_JDoS
    #JDoS_term = JDoS * bit_pre_JDoS/(1-test*(x-E_G))
    return first_bit * JDoS_term

def Elliott(x, A, E_G, E_B, sigma, exciton_bit=exciton_bit, general_bit=general_bit):
    alpha_e = exciton_bit(x, A, E_G, E_B, sigma)
    alpha_c = general_bit(x, A, E_G, E_B)

    return alpha_e + alpha_c

def convolution(x, A, E_G, E_B, sigma, sigma_convolve, Elliott_func=Elliott):
    Elliott_101 = Elliott_func(x, A=A, E_G=E_G, E_B=E_B, sigma=sigma)
    #dx = x[1]-x[0]
    #convolved = scipy.signal.convolve(Elliott_101, normal_dist, mode="same") * dx
    #plt.plot(x, convolved, label="Convolved")
    #plt.xlim(1.5, 2)
    #plt.ylim(0, np.max(convolved))
    #plt.legend()
    #plt.show()

    #make x-range to properly convolve every time. 
    x_new = np.linspace(-10, 10, 20000)
    dx = x_new[1] - x_new[0]
    normal_dist_newX = normal_dist = ((np.sqrt(2*np.pi*(sigma_convolve**2)))**(-1))*np.exp((-(x_new)**2)/(2*(sigma_convolve**2)))
    Elliott_101_interp = np.interp(x=x_new, xp=x, fp=Elliott_101)
    new_x_convol = scipy.signal.convolve(Elliott_101_interp, normal_dist_newX, mode="same")*dx

    #put back onto old x values:
    convolved = np.interp(x=x, xp=x_new, fp=new_x_convol)
    return convolved 

def questionable_choice(input_name, value):
    if input_name == "A0":
        default_value = default_scale_factor
    elif input_name == "EG0":
        default_value = default_EG
    elif input_name == "sigma0":
        default_value = default_sigma
    elif input_name == "sigma_conv0":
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
A0 = parser.parse_args().scale_factor
#B0 = 13.0932
EG0 = parser.parse_args().BandGap
EB0 = parser.parse_args().BindingEnergy
sigma0 = parser.parse_args().sigma
sigma_conv0 = parser.parse_args().sigmaconv
Range_min = parser.parse_args().FitRangeMin
Range_max = parser.parse_args().FitRangeMax

perovskite = parser.parse_args().perovskite
#print(perovskite)

#Range_string = parser.parse_args().FitRange
#Range_min = Range_string.split("->")[0].strip() # remove everything after the "-" in the item called "short_key"
#Range_max = Range_string.split("->")[1].strip()

updated_A0 = questionable_choice("A0", A0)
if updated_A0 != None:
    A0 = updated_A0
updated_EG0 = questionable_choice("EG0", EG0)
if updated_EG0 != None:
    EG0 = updated_EG0
updated_EB0 = questionable_choice("EB0", EB0)
if updated_EB0 != None:
    EB0 = updated_EB0
updated_sigma0 = questionable_choice("sigma0", sigma0)
if updated_sigma0 != None:
    sigma0 = updated_sigma0
updated_sigma_conv0 = questionable_choice("sigma_conv0", sigma_conv0)
if updated_sigma_conv0 != None:
    sigma_conv0 = updated_sigma_conv0
updated_Range_min = questionable_choice("Fit_Range_Min", Range_min)
if updated_Range_min != None:
    Range_min = updated_Range_min
updated_Range_max = questionable_choice("Fit_Range_Max", Range_max)
if updated_Range_max != None:
    Range_max = updated_Range_max

#fr"X:\ramadan_group\FTIR Spectrometer\Data\Richard R\Third_samples"

naming_system = re.compile(fr"(.+).(\d+).dpt")
for file in directory.glob("*.*.dpt"):
    name = naming_system.match(file.name).group(1)
    sample_measurement_number = naming_system.match(file.name).group(2)
    # Read tab-separated values directly with no header
    df = pd.read_csv(file, sep="\t", header=None, names=["wavenumber", "absorption"], dtype=float)
    dictionary[f"{name}_{sample_measurement_number}"] = df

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
def EvToNm(eV):
    eV = np.asarray(eV)
    save_eV = np.where(eV <= 0, 1e-3, eV)
    return (h * c0 / (save_eV * e)) * (10 ** 9)
def NmToEv(nm):
    nm = np.asarray(nm)
    safe_nm = np.where(nm <= 0, 1e-3, nm)
    return (h * c0/ (safe_nm * e)) * (10 ** 9)

param_dict = {"key": [],
              "Bandgap": [],
              "Bandgap Error": [],
              "Binding Energy": [],
              "Binding Energy Error": [],
              "SigmaEx": [],
              "SigmaEx Error": [],
              "SigmaConv": [],
              "SigmaConv Error": [],
              "Scale Factor": [],
              "Scale Factor Error": []}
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

    #initial guesses
    A0 = A0
    #B0 = 13.0932
    EG0 = EG0
    EB0 = EB0
    sigma0 = sigma0
    sigma_conv0 = sigma_conv0

    p0 = [A0, EG0, EB0, sigma0, sigma_conv0]
    bounds = ([0, 0, 0, 0.0000001, 0.0000001], [10, 10, 1, 1.0, 1.0])

    params, covariance = curve_fit(convolution, x, y, maxfev=100000, p0 = p0, bounds = bounds)

    # Uncertainties (1σ standard deviations)
    #(A_err, E_G_err, E_B_err, test_err) = np.sqrt(np.diag(covariance))
    #A, E_G, E_B, test = params
    (A_err, E_G_err, E_B_err, sigma_err, sigma_conv_err) = np.sqrt(np.diag(covariance))
    A, E_G, E_B, sigma, sigma_conv = params

    param_dict["key"].append(key)
    param_dict["Bandgap"].append(E_G)
    param_dict["Bandgap Error"].append(E_G_err)
    param_dict["Binding Energy"].append(E_B)
    param_dict["Binding Energy Error"].append(E_B_err)
    param_dict["SigmaEx"].append(sigma)
    param_dict["SigmaEx Error"].append(sigma_err)
    param_dict["SigmaConv"].append(sigma_conv)
    param_dict["SigmaConv Error"].append(sigma_conv_err)
    param_dict["Scale Factor"].append(A)
    param_dict["Scale Factor Error"].append(A_err)

    #print(*params)

    fig, ax = plt.subplots()
    #ax.figure()
    ax.scatter(x, y, s=2, label="Data")
    ax.plot(x, convolution(x, *params), color="red", label="Elliott Fit")
    ax.plot(x, exciton_bit(x, A, E_G, E_B, sigma), label="Exciton part")
    ax.plot(x, general_bit(x, A, E_G, E_B), label="Continuos part")
    #FA$_{{0.83}}$Cs$_{{0.17}}$Pb(I$_{{0.6}}$Br$_{{0.4}}$)$_{3}$
    if perovskite is not None:
        ax.set_title(fr"{perovskite}: (E$_g$ = {E_G:.3f} eV, E$_b$ = {E_B*1000:.1f} meV)")
    else:
        ax.set_title(fr"{key}: (E$_g$ = {E_G:.3f} eV, E$_b$ = {E_B*1000:.1f} meV)")
    ax.set_xlabel("Photon Energy (eV)")
    ax.set_ylabel(f"Absorption (O.D) - {ymin} O.D.")
    ax.legend()
    ax.tick_params(axis='both' , direction='in', which='both')
    
    secax = ax.secondary_xaxis('top', functions=(EvToNm, NmToEv))
    secax.set_xlabel('Wavelength (nm)')
    fig.set_tight_layout(True)
    if perovskite is None:
        fig.savefig(fr"Elliott fit {key}.jpeg")
        fig.savefig(fr"{fhfhf}\Elliott fit {key}.jpeg")
    else:
        fig.savefig(fr"Elliott fit {key} {perovskite}.jpeg")
        fig.savefig(fr"{fhfhf}\Elliott fit {key} {perovskite}.jpeg")
    plt.show()

#print all plots on top of one another. 
fig, ax = plt.subplots()
for key in dictionary.keys():
    x_preCut = np.asarray(dictionary_plot[f"{key}_x"])
    x_nm_preCut = np.asarray(dictionary_plot[f"{key}_x_nm"])
    y_preCut = np.asarray(dictionary_plot[f"{key}_y"])

    #print(x_preCut)

    x = []
    x_nm_cut = []
    y = []
    for index, val in enumerate(x_preCut):
        if val < 10 and val > 0: #2 and 1.6
            x.append(val)
            x_nm_cut.append(x_nm_preCut[index])
            y.append(y_preCut[index])

    x = np.array(x)
    x_nm_cut = np.array(x_nm_cut)
    y = np.array(y)

    #ymin = np.min(y)
    #y = y - ymin

    ax.plot(x, y, label=f"{key}")
ax.set_xlabel("Energy (eV)")
ax.set_ylabel("Absorbance (O.D.)")
ax.tick_params(axis='both', direction='in', which='both')
#plt.legend()

secax = ax.secondary_xaxis('top', functions=(EvToNm, NmToEv))
secax.set_xlabel('Wavelength (nm)')
secax.tick_params(axis="both", direction="in", which="both")

if perovskite is None:
    ax.set_title("All Plots Combined")
    fig.set_tight_layout(True)
    fig.savefig(fr"Combined Plots.jpeg")
    fig.savefig(fr"{fhfhf}\Combined Plots.jpeg")
else:
    ax.set_title(fr"All Plots Combined {perovskite}")
    fig.set_tight_layout(True)
    fig.savefig(fr"Combined Plots {perovskite}.jpeg")
    fig.savefig(fr"{fhfhf}\Combined Plots {perovskite}.jpeg")
plt.show()

#save the param data
#for key in param_dict.keys():
    #print(key, len(param_dict[key]))
df = pd.DataFrame(data=param_dict)
df.to_csv(fr"{fhfhf}\UV-Vis data", index=False)
df.to_csv(fr"UV-Vis data", index = False)