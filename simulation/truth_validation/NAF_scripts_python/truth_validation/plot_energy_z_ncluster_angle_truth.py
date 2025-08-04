import h5py
import os

import matplotlib
# matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary

import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True) #Latex style

import numpy as np
from scipy.optimize import curve_fit



###------I/O------###
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_11/run_000011_241009_16-05-44_photoelectrons.txt'
output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_11/truth'

plot_name_strings = ['energy.png','phi.png','z.png','nelectrons.png']
title_strings = ['Photon Energy','Phi Angle of Photoelectron','Depth Photoeffect','Number of Secondary Electrons']
X_axis_strings = ['Energy [keV]','$\Phi$ [rad]','Z [cm]','# Secondary Electrons']
bins_numbers = [50,80,100,50]
initial_cos2_parameter_guesses = [100.55717373, 1.00185706, -0.35695657]

###------I/O------###



###------cos**2 function------###

# Define the fitting function (cos^2)
def cos_squared(x, A, B, C):
    return A * np.cos(B * x)**2 + C

###------cos**2 function------###


###------Chi**2------###

# Define the chi-squared calculation function
def chi_squared(observed, expected):
    return np.sum((observed - expected)**2 / expected)

###------Chi**2------###


os.makedirs(output_path, exist_ok=True)

# Load data from a tab-separated text file
with open(file_path, 'r') as file:
    lines = file.readlines()
lines = lines[:-2] #Remove outside event/electrons info
lines = lines[:-85000]
data_string = ''.join(lines)
data_all = np.loadtxt(data_string.splitlines(), delimiter='\t')

# Remove the first and last columns (#Events and Degrad Seed)
data = data_all[:, 1:-1]
data[:, 0] /= 1000 # eV -> keV
num_columns = data.shape[1]

# Plot histograms for each column
for i in range(num_columns):
    column_data = data[:, i]

    plt.figure()

    if i == 3:
        bins_integer = int(max(column_data) - min(column_data) + 1) # Integer bin width
        hist, bins, patches = plt.hist(column_data, bins=bins_integer, color='blue', alpha=0.7)
    else:
        hist, bins, patches = plt.hist(column_data, bins=bins_numbers[i], color='blue', alpha=0.7)

    plt.xlabel(X_axis_strings[i], fontsize=14)
    plt.ylabel('# Events', fontsize=14)
    plt.title(title_strings[i], fontsize=14)
    plt.grid(True)


    # Calculate mean and standard deviation
    mean_value = np.mean(column_data)
    std_deviation = np.std(column_data)

    # Add a small statistics box
    stats_text = f'Entries: {len(column_data)}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
    plt.text(0.76, 0.84, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.5'))
    # plt.show()

    if i == 1: #Theta for cos**2 fitting
        bin_centers = (bins[:-1] + bins[1:]) / 2
        params, covariance = curve_fit(cos_squared, bin_centers, hist, initial_cos2_parameter_guesses)
        print("Optimised fit parameters cos**2 with chi**2 minimisation: "+str(params))

        expected_values = cos_squared(bins[:-1], *params)  #Calculate expected values from the model
        chi_squared_value = chi_squared(hist, expected_values)  #Calculate chi-squared value
        dof = len(bins) - len(params) #Get DoF
        print("Chi2 / DoF: "+str(chi_squared_value)+" / "+str(dof))
        plt.plot(bins[:-1], cos_squared(bins[:-1], *params), 'r-', label=f'cos$^2$ - Fit ($\\chi^2 / ndf$ = {chi_squared_value:.4f} / {dof:.0f})')    # Plot the fitted curve
        plt.legend(loc='upper right', bbox_to_anchor=(1.0, 0.8))

    # Save the histogram plot as an image in the output folder
    output_file = os.path.join(output_path, plot_name_strings[i])
    plt.savefig(output_file, dpi=400)
    plt.close()
