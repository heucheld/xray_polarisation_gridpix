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
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/test_markus_settings/truth/event_displays'

n_event_displays = 10 #How many events to plot in a map/display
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

for i in range(n_event_displays):
    values_as_strings = events[i].split()
    values_as_floats = [float(value) for value in values_as_strings]  #Convert the list of strings to a list of floats
    values_as_floats = [value for value in values_as_floats if value != 0.0] #Remove unknown 0.0 entries to get: x1, y1, z1, t1, x2, y2, z2, t2,....
    x_values = values_as_floats[0::4] #Finally slice lists for x,y,z,t lists
    y_values = values_as_floats[1::4]
    z_values = values_as_floats[2::4]
    t_values = values_as_floats[3::4]

    # Flag to check if event is well defined (same number of x,y,z,t parameters). If not: count and skip
    if not len(x_values) == len(y_values) == len(z_values):
        n_defect +=1
        continue

    #Debug
    # print(len(x_values))
    # print(len(y_values))
    # print(len(z_values))

    # Calculate distance of most separated pairs
    xy_max = most_separated_pair_distance(x_values, y_values)
    xz_max = most_separated_pair_distance(x_values, z_values)
    yz_max = most_separated_pair_distance(y_values, z_values)



    #--XY--#
    plt.figure()
    plt.scatter(x_values, y_values, s=10, c='red')

    plt.xlabel("X [µm]", fontsize=14)
    plt.ylabel('Y [µm]', fontsize=14, labelpad=-6)
    plt.title("Truth Start Secondary e- X-Y Projection", fontsize=14)
    plt.grid(True)

    # Get entries and calculate mean and standard deviation
    entries = len(x_values)
    x_mean = np.mean(x_values)
    y_mean = np.mean(y_values)
    x_std = np.std(x_values)
    y_std = np.std(y_values)

    # Add a small statistics box
    stats_text = f'Entries: {entries}\nMean X: {x_mean:.2f}\nStd X: {x_std:.2f}\nMean Y: {y_mean:.2f}\nStd Y: {y_std:.2f}\nMax. D: {xy_max:.2f}'
    plt.text(0.88, 0.75, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

    # Save the histogram plot as an image in the output folder
    output_file = os.path.join(output_path, "event_"+str(i)+"_xy.png")
    plt.savefig(output_file, dpi=400)
    plt.close()
    #--XY--#



    #--XZ--#
    plt.figure()
    plt.scatter(x_values, z_values, s=10, c='red')

    plt.xlabel("X [µm]", fontsize=14)
    plt.ylabel('Z [µm]', fontsize=14, labelpad=-6)
    plt.title("Truth Start Secondary e- X-Z Projection", fontsize=14)
    plt.grid(True)

    # Get entries and calculate mean and standard deviation
    entries = len(x_values)
    x_mean = np.mean(x_values)
    z_mean = np.mean(z_values)
    x_std = np.std(x_values)
    z_std = np.std(z_values)

    # Add a small statistics box
    stats_text = f'Entries: {entries}\nMean X: {x_mean:.2f}\nStd X: {x_std:.2f}\nMean Z: {z_mean:.2f}\nStd Z: {z_std:.2f}\nMax. D: {xz_max:.2f}'
    plt.text(0.88, 0.75, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

    # Save the histogram plot as an image in the output folder
    output_file = os.path.join(output_path, "event_"+str(i)+"_xz.png")
    plt.savefig(output_file, dpi=400)
    plt.close()
    #--XZ--#


    #--YZ--#
    plt.figure()
    plt.scatter(y_values, z_values, s=10, c='red')

    plt.xlabel("Y [µm]", fontsize=14)
    plt.ylabel('Z [µm]', fontsize=14, labelpad=-6)
    plt.title("Truth Start Secondary e- Y-Z Projection", fontsize=14)
    plt.grid(True)

    # Get entries and calculate mean and standard deviation
    entries = len(y_values)
    y_mean = np.mean(y_values)
    z_mean = np.mean(z_values)
    y_std = np.std(y_values)
    z_std = np.std(z_values)

    # Add a small statistics box
    stats_text = f'Entries: {entries}\nMean Y: {y_mean:.2f}\nStd Y: {y_std:.2f}\nMean Z: {z_mean:.2f}\nStd Z: {z_std:.2f}\nMax. D: {yz_max:.2f}'
    plt.text(0.88, 0.75, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

    # Save the histogram plot as an image in the output folder
    output_file = os.path.join(output_path, "event_"+str(i)+"_yz.png")
    plt.savefig(output_file, dpi=400)
    plt.close()
    #--YZ--#

    print("Event: "+str(i)+" processed.")

print("Done - Event displays plotted!")
print("Number of defect events: "+str(n_defect))
