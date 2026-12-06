# UV-Vis-Elliott-fitting
UV-Vis plotting and an Elliott fit for UV-Vis data from the C31 FTIR machine. The code should be able to run on the PLQY enviroment. You run the .py file via a visual studio code terminal and you run the code like this: uv run "{direcotry to file}\UV-Vis_Elliott_fit.py" --Directory "data_folder_directory" --Bandgap number --BindingEnergy number --sigma number --scale_factor number --FitRangeMin number --FitRangeMax number. The code does assume you have the reflectence data, though it does forcefully lower the y-axis so the Elliot fit can fit on an 0 absorbance baseline. 

You only technically need the --Directory "data_directory" for the code to run, but it will double check if you want to change the other values. You do not need to (and I probably would not reccomend) setting the scale factor or sigma values. The code will ask you to change them if you have not, because the Elliott fit can be finiky. I would reccomend changing the bandgap and exciton binding energy to values you would expect for your material though. Also if the plots are showing to little or too much of the absorption data, I would reccomend changeing the minimum &/ maximum fit ranges. This is mainly for perovskites with bandgaps not within 1.7eV<E_g<1.9 eV. I would put the bandgap in teh centre of the plot and only include the data that the Elliott fit should be plotted to. 

If anyone is using essoteric materials with very(actually stupendously) high bandgaps or whatnot, I would reccomend manually changing the curve_fit bounds. These are set to:

0-->10 for the scale factor
0-->10 for the bandgap
0-->1 for the exciton binding energy
0.0000001-->1 for the sigma/broadening factor

I highly doubt they will need to be changed often though --- if at all. 

If anything here si not explained well enough or you are having trouble with the code, just message me and I should be able ot fix it by the end of the day if I am not busy.
