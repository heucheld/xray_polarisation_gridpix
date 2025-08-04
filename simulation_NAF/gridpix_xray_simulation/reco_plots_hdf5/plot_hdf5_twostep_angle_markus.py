import h5py
import matplotlib
matplotlib.use('TKAgg') # NAF environment, loading of cvmfs things and MacOS X-Forward makes this neccessary
import matplotlib.pyplot as plt
plt.gca().ticklabel_format(useMathText=True)
import numpy as np
from scipy.integrate import quad

# Define the cos^2(x) function
def cos_squared(x):
    return np.cos(x) ** 2

# Create x-values and cos^2 values
x_values = np.linspace(-np.pi, np.pi, 100)
cos_squared = cos_squared(x_values)


# Open the HDF5 file in 'r' (read) mode
file_path = '/nfs/dust/iaxo/user/heucheld/simulation/GridPix_xray_simulation/run_10/TimePixAnalysis/gridpix_run10_sim_reco.h5'  # Replace with the path to your HDF5 file
dataset_name = 'reconstruction/run_10/chip_0/angle_twostate_screw'  # Replace with the dataset name you want to plot
# dataset_name = 'reconstruction/run_10/chip_0/angle_twostate_screw_2_alle'  # Replace with the dataset name you want to plot
# output_path = '/afs/desy.de/user/h/heucheld/plots/iaxo/simulation/GridPix_xray_simulation/run_9/reco_angle/'  # Replace with the output path
# output_file ='angle_two_step_markus.png'


file = h5py.File(file_path, 'r')
# Access the dataset
dataset = file[dataset_name]

# Extract the data from the dataset
data = dataset[:]
print(data[:100])

# # Create a histogram plot
# plt.hist(data, bins=50, label='Simulation', density=True)
# plt.xlabel(r'$\Theta$ [rad]', fontsize=12)
# plt.ylabel('Normalised # Events', fontsize=12)
# plt.title('Histogram: Markus 2-step cut-based reconstruction')
#
# # Plot the cos^2(x) function
# plt.plot(x_values, cos_squared, label='Expected: cos^2(x)', linestyle='--')
#
# # Calculate statistics
# num_entries = len(data)
# mean_value = np.mean(data)
# std_deviation = np.std(data)
#
# # Create a statistics box
# stats_text = f'Entries: {num_entries}\nMean: {mean_value:.2f}\nStd Dev: {std_deviation:.2f}'
# plt.text(0.79, 0.7, stats_text, transform=plt.gca().transAxes, bbox=dict(facecolor='white', edgecolor='black', boxstyle='round'))
#
# # Modify X-axis to display 10^X
# ax = plt.gca()
# ax.ticklabel_format(style='sci', axis='x', scilimits=(0,0))
# # ax.xaxis.get_offset_text().set_fontsize(10)
#
# # Display the legend
# plt.legend(loc='upper right')
#
# # Save the plot as an image
# plt.savefig(output_path+output_file)
#
# plt.show()
