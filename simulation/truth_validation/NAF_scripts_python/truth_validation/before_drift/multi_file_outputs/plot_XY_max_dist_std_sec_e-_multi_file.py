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

def calculate_distance(x1, y1, x2, y2):
    """Calculate Euclidean distance between two points."""
    return np.sqrt((x2 - x1)**2 + (y2 - y1)**2)


def most_separated_pair_distance(x_values, y_values):
    """Calculate the distance for the most separated pair of points."""
    max_distance = 0.0
    i = j = 0

    # Iterate through all pairs of points
    for i in range(len(x_values)):
        for j in range(i + 1, len(x_values)):
            distance = calculate_distance(x_values[i], y_values[i], x_values[j], y_values[j])
            if distance > max_distance:
                max_distance = distance

    return max_distance

###---- Function Definitions ----###


###------I/O------###
directory_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_6/Run_000006_231205_17-47-19_degrad/'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_6/truth/'
###------I/O------###


os.makedirs(output_path, exist_ok=True) # Make sure that output directory exists
OUT_files_list = find_OUT_files(directory_path) # Create list with names of degrad OUT files
# print(OUT_files_list)

## --- Loop over events --- ##
n_defect = 0 # Counter for not well defined events
max_dist_list = []
rms_x_list = []
rms_y_list = []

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

    # Calculate distance of most separated pairs and StD values and add to event lists
    max_dist_list.append(most_separated_pair_distance(x_values, y_values))
    rms_x_list.append(np.std(x_values))
    rms_y_list.append(np.std(y_values))

    print("Event: "+str(i)+" processed.")

print("Done - Max distances and StD calculated")
print("Number of defect events: "+str(n_defect))
print("Start to plot...")


### Plot Max Distance ###

plt.figure()
plt.hist(max_dist_list, range=(0,5000), bins=100, color='blue', alpha=0.7)

plt.xlabel('Max. Distance [µm]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Max. Distance between Pair of Electrons in Event', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(max_dist_list)
std_deviation = np.std(max_dist_list)

# Add a small statistics box
stats_text = f'Entries: {len(max_dist_list)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'max_distance_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot Max Distance ###


### Plot StD X ###

plt.figure()
plt.hist(rms_x_list, range=(0,5000), bins=100, color='blue', alpha=0.7)

plt.xlabel('StD. X [µm]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Standard Deviation X of Electron Position', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(rms_x_list)
std_deviation = np.std(rms_x_list)

# Add a small statistics box
stats_text = f'Entries: {len(rms_x_list)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'StD_X_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot StD X ###


### Plot StD Y ###

plt.figure()
plt.hist(rms_y_list, range=(0,5000), bins=100, color='blue', alpha=0.7)

plt.xlabel('StD. Y [µm]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Standard Deviation Y of Electron Position', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(rms_y_list)
std_deviation = np.std(rms_y_list)

# Add a small statistics box
stats_text = f'Entries: {len(rms_y_list)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'StD_Y_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot StD Y ###
