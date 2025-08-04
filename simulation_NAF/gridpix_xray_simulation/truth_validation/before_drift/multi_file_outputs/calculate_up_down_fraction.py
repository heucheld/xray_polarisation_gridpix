import h5py
import os
import csv

import matplotlib
matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary

import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True) #Latex style

import numpy as np
from scipy.optimize import curve_fit


###---- Function Definitions ----###

def remove_repeating_list_indices(start_position, interval, input_list):
    indices_to_remove = list(range(start_position, len(input_list), interval))
    for index in reversed(indices_to_remove):
        del input_list[index]

def find_OUT_files(directory_path):
    out_files = []
    for filename in os.listdir(directory_path):
        if filename.endswith(".OUT"):
            out_files.append(filename)
    return out_files

###---- Function Definitions ----###


###------I/O------###
directory_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_6/Run_000006_231205_17-47-19_degrad/'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_6/truth/'
# directory_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_5/Run_000005_231129_13-40-53_degrad/'
# output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_5/truth/'
###------I/O------###


os.makedirs(output_path, exist_ok=True) # Make sure that output directory exists
OUT_files_list = find_OUT_files(directory_path) # Create list with names of degrad OUT files
# print(OUT_files_list)

## --- Loop over events --- ##
n_defect = 0 # Counter for not well defined events
mean_z_list = []
signum_z_list = []

for i in range(len(OUT_files_list)):

    with open(directory_path+OUT_files_list[i], 'r', newline='') as file:
        lines = file.readlines() # Read in lines of file

    lines.pop(0) #Remove first line (global event info)
    sec_electrons_line = lines[:1]# Remove all lines after the secondary electron info. There should be none, just to make sure due to old version with multi degrad events.
    values_as_strings = sec_electrons_line[0].split()
    values_as_floats = [float(value) for value in values_as_strings]  #Convert the list of strings to a list of floats

    #Remove unknown 0.0 entries to get: x1, y1, z1, t1, x2, y2, z2, t2,....
    remove_repeating_list_indices(4, 7, values_as_floats) # First 0.0 value every 7th position
    remove_repeating_list_indices(4, 6, values_as_floats) # Second 0.0 value every 6th position
    remove_repeating_list_indices(4, 5, values_as_floats) # Third 0.0 value every 5th position

    x_values = values_as_floats[0::4] #Finally slice lists for x,y,z,t lists
    y_values = values_as_floats[1::4]
    z_values = values_as_floats[2::4]
    t_values = values_as_floats[3::4]

    # Flag to check if event is well defined (same number of x,y,z,t parameters). If not: count and skip
    if not len(x_values) == len(y_values) == len(z_values):
        n_defect +=1
        continue

    # Get earlierst and latest electron times and calculate differen (event duration)
    mean_z_list.append(np.mean(z_values))

    print("Event: "+str(i)+" processed.")

# Check if elements are positive or negative
positive_elements = [x for x in mean_z_list if x > 0]
negative_elements = [x for x in mean_z_list if x < 0]

# Calculate the total number of positive and negative floats
total_positive = len(positive_elements)
total_negative = len(negative_elements)
total_event_number = len(mean_z_list)
relative_positive = 100*total_positive/total_event_number
relative_negative = 100*total_negative/total_event_number

print("Done - fraction of z-up/down events calculated")
print(f"Z-up events: {relative_positive:.2f}%")
print(f"Z-down events: {relative_negative:.2f}%")
print("Number of defect events: "+str(n_defect))
print("Start to plot...")
