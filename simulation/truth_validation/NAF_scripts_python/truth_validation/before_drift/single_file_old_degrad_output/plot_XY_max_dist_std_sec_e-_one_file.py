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
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/test_markus_settings/DEGRAD.OUT'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/test_markus_settings/truth/'
###------I/O------###

os.makedirs(output_path, exist_ok=True)

# Read in lines of file
with open(file_path, 'r', newline='') as file:

    # reader = csv.reader(file, delimiter='\t')
    lines = file.readlines()

lines.pop(0) #First event info line to remove
events = lines[::2]# Remove every second line to get the secondary electron information for each event only
# print(len(events))

## --- Loop over events --- ##
n_defect = 0 # Counter for not well defined events
max_dist_list = []
rms_x_list = []
rms_y_list = []


for i in range(len(events)):
    values_as_strings = events[i].split()
    values_as_floats = [float(value) for value in values_as_strings]  #Convert the list of strings to a list of floats
    values_as_floats = [value for value in values_as_floats if value != 0.0] #Remove unknown 0.0 entries to get: x1, y1, z1, t1, x2, y2, z2, t2,....
    x_values = values_as_floats[0::4] #Finally slice lists for x,y,z,t lists
    y_values = values_as_floats[1::4]
    z_values = values_as_floats[2::4]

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
plt.hist(max_dist_list, bins=100, color='blue', alpha=0.7)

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
plt.hist(rms_x_list, bins=100, color='blue', alpha=0.7)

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
plt.hist(rms_y_list, bins=100, color='blue', alpha=0.7)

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
