import h5py
import os
import csv

import matplotlib
# matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary

import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True) #Latex style

import numpy as np
from scipy.optimize import curve_fit


###---- Function Definitions ----###

def remove_repeating_list_indices(start_position, interval, input_list):
    indices_to_remove = list(range(start_position, len(input_list), interval))
    for index in reversed(indices_to_remove):
        del input_list[index]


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
input_file = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_13/run_000013_241015_12-37-08_degrad_electrons.csv'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_13/truth/degrad/event_displays'

n_event_displays = 20 #How many events to plot in a map/display
###------I/O------###



os.makedirs(output_path, exist_ok=True) # Make sure that output directory exists


# Open CSV File
with open(input_file, 'r', newline='') as csvfile:
    # Create a CSV reader object
    csvreader = csv.reader(csvfile)
    next(csvreader) # Skip the first line (header)

    n_defect = 0 # Counter for not well defined events
    n_events = 0 # Number of processed events

    ## --- Loop over events --- ##
    for row in csvreader:
        if n_events <= n_event_displays:
            string_event_info_electrons = row[0].split('\t') # Read in values from tab separated string
            float_event_info_electrons = [float(element) for element in string_event_info_electrons] # Convert to floats
            float_event_info_electrons = float_event_info_electrons[1:] # Remove event number to get format: x1, y1, z1, t1,...
            x_values = float_event_info_electrons[0::4] #Finally slice lists for x,y,z,t lists
            y_values = float_event_info_electrons[1::4]
            z_values = float_event_info_electrons[2::4]
            t_values = float_event_info_electrons[3::4]

            print("Earliest t in list: "+str(min(t_values)))
            print("Latest t in list: "+str(max(t_values)))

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
            # scatter = plt.scatter(x_values, y_values, s=10, c=t_values, cmap='viridis', vmin=0.0, vmax=200.0)
            scatter = plt.scatter(x_values, y_values, s=10, c=t_values, cmap='viridis')

            # Add a color bar to the right of the plot
            colorbar = plt.colorbar(scatter, pad=0.01)
            colorbar.set_label('Time [ps]')

            plt.xlabel("X [µm]", fontsize=14)
            plt.ylabel('Y [µm]', fontsize=14, labelpad=0)
            plt.title("Truth Start Secondary e- X-Y Projection", fontsize=14)
            plt.grid(True)

            # Get entries and calculate mean and standard deviation
            entries = len(x_values)
            x_mean = np.mean(x_values)
            y_mean = np.mean(y_values)
            x_std = np.std(x_values)
            y_std = np.std(y_values)

            # print(x_mean)
            # print(x_values)

            # Add a small statistics box
            stats_text = f'Entries: {entries}\nMean X: {x_mean:.2f}\nStd X: {x_std:.2f}\nMean Y: {y_mean:.2f}\nStd Y: {y_std:.2f}\nMax. D: {xy_max:.2f}'
            stats_box = plt.text(0.76, 0.77, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.2', alpha=0.6))
            stats_box.set_fontsize(8)  # Adjust the size as needed

            # Save the histogram plot as an image in the output folder
            output_file = os.path.join(output_path, "event_"+str(n_events)+"_xy.png")
            plt.savefig(output_file, dpi=400)
            plt.close()
            #--XY--#



            #--XZ--#
            plt.figure()
            scatter = plt.scatter(x_values, z_values, s=10, c=t_values, cmap='viridis')

            # Add a color bar to the right of the plot
            colorbar = plt.colorbar(scatter, pad=0.01)
            colorbar.set_label('Time [ps]')

            plt.xlabel("X [µm]", fontsize=14)
            plt.ylabel('Z [µm]', fontsize=14, labelpad=0)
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
            stats_box = plt.text(0.76, 0.77, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.2', alpha=0.6))
            stats_box.set_fontsize(8)  # Adjust the size as needed

            # Save the histogram plot as an image in the output folder
            output_file = os.path.join(output_path, "event_"+str(n_events)+"_xz.png")
            plt.savefig(output_file, dpi=400)
            plt.close()
            #--XZ--#


            #--YZ--#
            plt.figure()
            scatter = plt.scatter(y_values, z_values, s=10, c=t_values, cmap='viridis')

            # Add a color bar to the right of the plot
            colorbar = plt.colorbar(scatter, pad=0.01)
            colorbar.set_label('Time [ps]')

            plt.xlabel("Y [µm]", fontsize=14)
            plt.ylabel('Z [µm]', fontsize=14, labelpad=0)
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
            stats_box = plt.text(0.76, 0.77, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.2', alpha=0.6))
            stats_box.set_fontsize(8)  # Adjust the size as needed

            # Save the histogram plot as an image in the output folder
            output_file = os.path.join(output_path, "event_"+str(n_events)+"_yz.png")
            plt.savefig(output_file, dpi=400)
            plt.close()
            #--YZ--#

            print("Event: "+str(n_events)+" processed.")
            n_events+=1

print("Done - Event displays plotted!")
print("Number of defect events: "+str(n_defect))
