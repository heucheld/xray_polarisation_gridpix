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
input_file = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_12_1/run_000012_241010_12-55-23_post_drift_electrons.csv'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_12_1/truth/post_drift'
###------I/O------###



os.makedirs(output_path, exist_ok=True) # Make sure that output directory exists


# Open CSV File
with open(input_file, 'r', newline='') as csvfile:
    # Create a CSV reader object
    csvreader = csv.reader(csvfile)
    next(csvreader) # Skip the first line (header)

    n_defect = 0 # Counter for not well defined events
    event = 0
    t_start = []
    t_end = []
    t_duration = []

    ## --- Loop over events --- ##
    for row in csvreader:
        string_event_info_electrons = row[0].split('\t') # Read in values from tab separated string
        float_event_info_electrons = [float(element) for element in string_event_info_electrons] # Convert to floats
        float_event_info_electrons = float_event_info_electrons[1:] # Remove event number to get format: x1, y1, z1, t1,...
        x_values = float_event_info_electrons[0::4] #Finally slice lists for x,y,z,t lists
        y_values = float_event_info_electrons[1::4]
        z_values = float_event_info_electrons[2::4]
        t_values = float_event_info_electrons[3::4]

        # print("Earliest t in list: "+str(min(t_values)))
        # print("Latest t in list: "+str(max(t_values)))

        # Flag to check if event is well defined (same number of x,y,z,t parameters). If not: count and skip
        if not len(x_values) == len(y_values) == len(z_values):
            n_defect +=1
            continue

        #Debug
        # print(len(x_values))
        # print(len(y_values))
        # print(len(z_values))

#######
        # Calculate distance of most separated pairs and RMS in X and Y
        if len(t_values) == 1:
            t_start.append(min(t_values))
            t_end.append(max(t_values))
            t_duration.append(0.0)

        elif len(t_values) == 0:
            t_start.append(0.0)
            t_end.append(0.0)
            t_duration.append(0.0)

        else:
            t_start.append(min(t_values))
            t_end.append(max(t_values))
            t_duration.append(max(t_values) - min(t_values))

        event += 1
        print("Event: "+str(event)+" processed.")

        if event == 15000:
            break
#######

print("Done - Times calculated")
print("Number of defect events: "+str(n_defect))
print("Start to plot...")


### Plot Histogram Earliest e- ###

plt.figure()
hist, bins, patches = plt.hist(t_start, range=(0,1000), bins=100, color='blue', alpha=0.7)

# Calculate number of overlow bins
overflow_bins = len([element for element in t_start if element > 10])


plt.xlabel('Time [ps]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Time of Earliest Secondary Electron', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(t_start)
std_deviation = np.std(t_start)

# Add a small statistics box
stats_text = f'Entries: {len(t_start)} - Post Drift on Anode\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}\nOverflow: {overflow_bins:.0f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'earliest_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot Histogram Earliest e- ###

### Plot Histogram Latest e- ###

plt.figure()
plt.hist(t_end, range=(0,1000), bins=100, color='blue', alpha=0.7)

# Calculate number of overlow bins
overflow_bins = len([element for element in t_end if element > 2000])

plt.xlabel('Time [ps]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Time of Latest Secondary Electron', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(t_end)
std_deviation = np.std(t_end)

# Add a small statistics box
stats_text = f'Entries: {len(t_end)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}\nOverflow: {overflow_bins:.0f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'latest_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot Histogram Latest e- ###


### Plot Histogram Time Difference Latest - Earliest ###

plt.figure()
plt.hist(t_duration, range=(0,1000), bins=100, color='blue', alpha=0.7)

# Calculate number of overlow bins
overflow_bins = len([element for element in t_duration if element > 2000])

plt.xlabel('Time [ps]', fontsize=14)
plt.ylabel('# Events', fontsize=14)
plt.title('Time Difference Latest-Earliest Secondary Electron', fontsize=14)
plt.grid(True)


# Calculate mean and standard deviation
mean_value = np.mean(t_duration)
std_deviation = np.std(t_duration)

# Add a small statistics box
stats_text = f'Entries: {len(t_duration)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}\nOverflow: {overflow_bins:.0f}'
plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))

# Save the histogram plot as an image in the output folder
output_file = os.path.join(output_path, 'event_total_time_e-.png')
plt.savefig(output_file, dpi=400)
plt.close()

### Plot Histogram Time Difference Latest - Earliest ###
