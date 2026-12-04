# UV-Vis-Elliott-fitting
UV-Vis plotting and an Elliott fit for UV-Vis data from the C31 FTIR machine. The code should be able to run on the PLQY enviroment. You run the .py file via a visual studio code terminal and you run the code like this: uv run "{direcotry to file}\UV-Vis_Elliott_fit.py" --Directory "data_folder_directory" --Bandgap number --BindingEnergy number --sigma number --scale_factor number. 

You only technically need the --Directory "data_directory" for the code to run, but it will double check if you want to change the other values. You do not need to (and I probably would not reccomend) setting the scale factor or sigma values. The code will ask you to change them if you have not, because the Elliott fit can be finiky. I would reccomend changing the bandgap and exciton binding energy to values you would expect for your material though. 

If anyone is using essoteric materials with very high bandgaps or whatnot, I would reccomend manually changing the curve_fit bounds. These are set to:

0-->10 for the scale factor
0-->10 for the bandgap
0-->1 for the exciton binding energy
0.0000001-->1 for the sigma/broadening factor

I highly doubt they will need to be changed often though. 
